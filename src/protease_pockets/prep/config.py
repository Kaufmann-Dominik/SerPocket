"""Preparation configuration: generic defaults plus optional per-target overrides (all validated)."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator

from ..config import ConfigError, Settings, read_yaml


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid")


class Preprocessing(_Strict):
    assign_bond_orders: bool = True
    add_hydrogens: bool = True
    inspect_disulfides: bool = True
    fill_side_chains: bool = True
    fill_loops: bool = True
    add_oxt: bool = True
    max_states: int = Field(1, ge=1)
    retain_primary_ligand: bool = True


class Cleaning(_Strict):
    to_uniprot_numbering: bool = True
    back_mutate_to_uniprot: bool = True
    split_mature_chains: bool = True
    remove_adjuvants: bool = True
    remove_glycans: bool = True
    cofactor_radius: float = Field(12.0, gt=0)
    cap_termini: bool = True
    cap_min_ligand_distance: float = Field(12.0, ge=0)
    copy_water_keep_distance: float = Field(3.5, ge=0)


class Waters(_Strict):
    policy: Literal["keep_all", "delete_far"] = "keep_all"
    far_distance: float = Field(5.0, gt=0)


class Refinement(_Strict):
    optimise_h_bonds: bool = True
    propka: bool = True
    label_pkas: bool = True
    minimise: bool = True
    heavy_atom_rmsd_cutoff: float = Field(0.3, gt=0)


class Jobs(_Strict):
    host: str = "localhost:4"
    timeout_s: int = Field(3600, gt=0)


class EnergyCheck(_Strict):
    enabled: bool = True


class VersusOriginal(_Strict):
    protein_heavy_atom_rmsd_max: float
    binding_site_heavy_atom_rmsd_max: float
    ligand_heavy_atom_rmsd_max: float
    water_match_distance: float


class RunToRun(_Strict):
    binding_site_protonation_identical: bool
    disulfides_identical: bool
    waters_identical: bool
    ligand_identity_identical: bool
    protein_heavy_atom_rmsd_max: float
    ligand_heavy_atom_rmsd_max: float


class Validation(_Strict):
    binding_site_radius: float = Field(5.0, gt=0)
    versus_original: VersusOriginal
    run_to_run: RunToRun
    chi_deviation_report_deg: float = 30.0
    clash_allowable_overlap: float = 0.4


class Export(_Strict):
    """Derivative files: ligand elements that are left uncapped when a covalent bond is cut (D36)."""

    uncapped_ligand_elements: list[str] = Field(default_factory=list)


class QC(_Strict):
    """Report-only limits of the Spec 3.3 quality control (values outside are flagged for manual review)."""

    chain_identity_min: float = Field(0.95, gt=0, le=1)
    domain_coverage_min: float = Field(0.95, gt=0, le=1)
    triad_his_ser_max: float = Field(4.0, gt=0)
    gap_site_distance: float = Field(10.0, gt=0)
    site_clash_max: int = Field(0, ge=0)
    ligand_bond_delta_max: float = Field(0.10, gt=0)
    ligand_angle_delta_max: float = Field(10.0, gt=0)
    site_water_loss_max_fraction: float = Field(0.25, ge=0, le=1)
    negative_control_targets: list[str] = Field(default_factory=list)


class Overrides(_Strict):
    """Per-target manual decisions. Anything set here must be justified and is logged."""

    ligand: str | None = None
    keep_hets: list[str] = Field(default_factory=list)
    remove_hets: list[str] = Field(default_factory=list)
    remove_chains: list[str] = Field(default_factory=list)   # author chain ids of the input mmCIF
    cap_termini: bool | None = None
    justification: str | None = None

    def applied(self) -> dict[str, Any]:
        return {k: v for k, v in self.model_dump().items() if k != "justification" and v not in (None, [])}

    @model_validator(mode="after")
    def _needs_justification(self) -> "Overrides":
        if self.applied() and not (self.justification or "").strip():
            raise ValueError("overrides require a non-empty 'justification'")
        return self


class PrepConfig(_Strict):
    reference_ph: float = Field(7.4, gt=0, lt=14)
    epik_ph_range: float = Field(0.5, ge=0)
    force_field: Literal["S-OPLS", "OPLS_2005"] = "S-OPLS"
    preprocessing: Preprocessing = Field(default_factory=Preprocessing)
    cleaning: Cleaning = Field(default_factory=Cleaning)
    waters: Waters = Field(default_factory=Waters)
    refinement: Refinement = Field(default_factory=Refinement)
    jobs: Jobs = Field(default_factory=Jobs)
    energy_check: EnergyCheck = Field(default_factory=EnergyCheck)
    validation: Validation
    export: Export = Field(default_factory=Export)
    qc: QC = Field(default_factory=QC)
    overrides: Overrides = Field(default_factory=Overrides)


class HetGroups(_Strict):
    adjuvants: list[str]
    ions: list[str]
    cofactors: list[str]
    water: list[str]
    glycans: list[str] = Field(default_factory=list)

    def classify(self, resname: str) -> str:
        r = resname.strip().upper()
        if r in self.water:
            return "water"
        if r in self.adjuvants:
            return "adjuvant"
        if r in self.ions or r in self.cofactors:
            return "cofactor"
        if r in self.glycans:
            return "glycan"
        return "unknown"


def _dir(settings: Settings) -> Path:
    return settings.config_dir / "preparation"


def load_het_groups(settings: Settings) -> HetGroups:
    try:
        return HetGroups.model_validate(read_yaml(_dir(settings) / "het_groups.yaml"))
    except ValueError as exc:
        raise ConfigError(f"het_groups.yaml: {exc}") from exc


def load_prep_config(settings: Settings, target_id: str | None = None) -> tuple[PrepConfig, list[Path]]:
    """Generic defaults merged with ``targets/<TARGET>.yaml`` (only an ``overrides:`` block is allowed there).

    Returns the config and the files it was built from (for the config hash).
    """
    files = [_dir(settings) / "default.yaml"]
    raw = dict(read_yaml(files[0]) or {})
    if "overrides" in raw:
        raise ConfigError("default.yaml must not contain 'overrides' (target-specific)")
    if target_id:
        tfile = _dir(settings) / "targets" / f"{target_id}.yaml"
        if tfile.is_file():
            files.append(tfile)
            traw = read_yaml(tfile) or {}
            extra = set(traw) - {"overrides"}
            if extra:
                raise ConfigError(f"{tfile}: only an 'overrides' block is allowed, found {sorted(extra)}")
            raw["overrides"] = traw.get("overrides") or {}
    try:
        return PrepConfig.model_validate(raw), files
    except ValueError as exc:
        raise ConfigError(f"preparation config for {target_id or 'default'}: {exc}") from exc
