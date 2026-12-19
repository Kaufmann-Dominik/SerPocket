"""Validation of prepared structures: versus the original experimental structure and run versus run.

There is no manual reference (decision D17); equivalence to a Maestro GUI preparation is therefore NOT claimed.
Tolerances come from ``config/preparation/default.yaml`` and are fixed before any comparison.
"""

from __future__ import annotations

import logging
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from ..config import Settings
from ..provenance import read_json, runtime_info, utc_now, write_json
from ..schrodinger_bridge import Bridge
from .config import PrepConfig, load_prep_config

log = logging.getLogger(__name__)


@dataclass
class Check:
    name: str
    passed: bool
    value: Any
    tolerance: Any
    comment: str = ""


def _layers(inchi: str | None) -> dict[str, str]:
    """Connectivity (c) and stereo (t, m, s) layers of an InChI; the formula, H (/h), charge (/q) and protonation (/p)
    layers are left out because they describe the protonation state."""
    return {p[0]: p[1:] for p in (inchi or "").split("/")[1:] if p and p[0] in "cmst"}


def _ligand_same(a: dict, b: dict) -> tuple[bool, str]:
    """Same compound: identical heavy-atom bonds and stereochemistry. Protonation/charge differences are NOT a failure
    (a preparation at pH 7.4 is expected to change them; they are reported separately). A terminal OXT added by
    prepwizard (-addOXT) to an incomplete C-terminus (peptide ligands) is allowed and noted."""
    if not a or not b:
        return False, "ligand missing in one structure"
    ba, bb = set(a.get("heavy_bonds", [])), set(b.get("heavy_bonds", []))
    extra = bb - ba
    added_oxt = bool(extra) and all("OXT" in x for x in extra)
    if ba - bb or (extra and not added_oxt):
        return False, f"heavy-atom bonds differ: only original {sorted(ba - bb)[:4]}, only prepared {sorted(extra)[:4]}"
    notes = []
    if added_oxt:
        notes.append("terminal OXT added by prepwizard (-addOXT)")
        la = sorted(x.split(":", 1)[-1] for x in a.get("stereocentres", []))
        lb = sorted(x.split(":", 1)[-1] for x in b.get("stereocentres", []))
        if la != lb:
            return False, f"stereocentre labels differ: {la} vs {lb}"
    else:
        la, lb = _layers(a.get("inchi")), _layers(b.get("inchi"))
        if la != lb:
            return False, f"connectivity/stereo layers of the InChI differ: {la} vs {lb}"
    if a.get("formal_charge") != b.get("formal_charge") or a.get("n_h") != b.get("n_h"):
        notes.append(f"protonation state differs (charge {a.get('formal_charge')} -> {b.get('formal_charge')}, "
                     f"{a.get('n_h')} -> {b.get('n_h')} H; expected at the reference pH)")
    if a.get("smiles_heavy") != b.get("smiles_heavy") and a.get("formal_charge") == b.get("formal_charge"):
        notes.append(f"same compound but different tautomer/H position: {a.get('smiles_heavy')} vs {b.get('smiles_heavy')}")
    return True, "; ".join(notes)


def evaluate_vs_original(cmp: dict, cfg: PrepConfig) -> tuple[list[Check], dict[str, Any]]:
    t = cfg.validation.versus_original
    lig = cmp.get("ligand", {})
    same, note = _ligand_same(lig.get("identity_a", {}), lig.get("identity_b", {}))
    checks = [
        Check("protein heavy-atom RMSD to original (A)", cmp["protein"]["rmsd_in_place"] <= t.protein_heavy_atom_rmsd_max,
              cmp["protein"]["rmsd_in_place"], f"<= {t.protein_heavy_atom_rmsd_max}",
              f"{cmp['protein']['n_atoms']} matched atoms; fitted RMSD {cmp['protein']['rmsd_fitted']}"),
        Check("binding-site heavy-atom RMSD to original (A)",
              cmp["binding_site"]["rmsd_in_place"] <= t.binding_site_heavy_atom_rmsd_max,
              cmp["binding_site"]["rmsd_in_place"], f"<= {t.binding_site_heavy_atom_rmsd_max}",
              f"{cmp['binding_site']['n_residues']} residues within {cmp['binding_site']['radius']} A of the ligand"),
        Check("ligand heavy-atom RMSD to original (A)", lig.get("rmsd_in_place", 99) <= t.ligand_heavy_atom_rmsd_max,
              lig.get("rmsd_in_place"), f"<= {t.ligand_heavy_atom_rmsd_max}",
              f"{lig.get('n_atoms_matched')} of {lig.get('n_heavy_a')} heavy atoms matched by name"),
        Check("ligand identity (heavy-atom connectivity and stereochemistry)", same, same, "identical", note),
        Check("disulfide connectivity identical to original", cmp["disulfides"]["identical"],
              cmp["disulfides"]["b"], cmp["disulfides"]["a"]),
        Check("no residue of the original lost", not cmp["residues_only_in_a"], cmp["residues_only_in_a"], "none"),
    ]
    prot = [p for p in cmp["protonation"] if p["differs"]]
    info = {
        "residues_added_by_preparation": cmp["residues_only_in_b"],
        "protonation_differences": prot,
        "protonation_not_comparable": sum(1 for p in cmp["protonation"] if not p.get("comparable", True)),
        "binding_site_protonation_differences": [p for p in prot if p["site"]],
        "waters": cmp["waters"],
        "torsion_differences_over_threshold": cmp["torsions_over_threshold"],
        "clashes_original": cmp["clashes"]["a"], "clashes_prepared": cmp["clashes"]["b"],
    }
    return checks, info


def evaluate_run_to_run(cmp: dict, cfg: PrepConfig) -> tuple[list[Check], dict[str, Any]]:
    t = cfg.validation.run_to_run
    lig = cmp.get("ligand", {})
    ia, ib = lig.get("identity_a", {}), lig.get("identity_b", {})
    same = bool(ia) and ia.get("inchi") == ib.get("inchi") and ia.get("heavy_bonds") == ib.get("heavy_bonds") \
        and ia.get("formal_charge") == ib.get("formal_charge") and ia.get("smiles_heavy") == ib.get("smiles_heavy")
    note = "" if same else "ligand differs between the runs (InChI, bonds, charge or tautomer)"
    site_diff = [p for p in cmp["protonation"] if p["differs"] and p["site"]]
    all_diff = [p for p in cmp["protonation"] if p["differs"]]
    w = cmp["waters"]
    checks = [
        Check("protein heavy-atom RMSD run vs run (A)", cmp["protein"]["rmsd_in_place"] <= t.protein_heavy_atom_rmsd_max,
              cmp["protein"]["rmsd_in_place"], f"<= {t.protein_heavy_atom_rmsd_max}"),
        Check("ligand heavy-atom RMSD run vs run (A)", lig.get("rmsd_in_place", 99) <= t.ligand_heavy_atom_rmsd_max,
              lig.get("rmsd_in_place"), f"<= {t.ligand_heavy_atom_rmsd_max}"),
        Check("binding-site protonation identical", (not site_diff) or not t.binding_site_protonation_identical,
              [p["residue"] for p in site_diff], "none differ"),
        Check("disulfides identical", cmp["disulfides"]["identical"] or not t.disulfides_identical,
              cmp["disulfides"]["identical"], "identical"),
        Check("waters identical (count and positions)", (w["lost"] == 0 and w["new"] == 0) or not t.waters_identical,
              {"lost": w["lost"], "new": w["new"], "n": [w["n_a"], w["n_b"]]}, "identical"),
        Check("ligand identity identical (incl. tautomer)", same or not t.ligand_identity_identical,
              same, "identical", note),
    ]
    info = {"all_protonation_differences": all_diff, "torsion_differences_over_threshold": cmp["torsions_over_threshold"],
            "clashes_a": cmp["clashes"]["a"]["count"], "clashes_b": cmp["clashes"]["b"]["count"]}
    return checks, info


class Validation:
    def __init__(self, settings: Settings, target: str, labels: list[str], dry_run: bool = False):
        self.s, self.target, self.labels = settings, target, labels
        self.cfg, self.cfg_files = load_prep_config(settings, target)
        self.bridge = Bridge(settings.environment.schrodinger, dry_run=dry_run)
        self.runs = {lab: settings.data_dir / "prepared" / target / lab for lab in labels}

    def _final(self, run_dir: Path, plan: dict) -> Path:
        """The saved prepared complex of a run (tracked in git; the working copy refine-out.maegz is not)."""
        return run_dir / f"{self.target}_{plan['pdb_id']}_prepared_{run_dir.name}.maegz"

    def _compare(self, a: dict, b: dict, plan: dict) -> dict:
        v = self.cfg.validation
        return self.bridge.run_module("prep_compare", {
            "a": a, "b": b, "plan": plan, "radius": v.binding_site_radius,
            "water_match_distance": v.versus_original.water_match_distance,
            "chi_report_deg": v.chi_deviation_report_deg, "clash_overlap": v.clash_allowable_overlap}, timeout=1800)

    def _qc(self, run_dir: Path, plan: dict) -> dict[str, Any]:
        """Spec 3.3 quality control of the reference run (report-only, D33)."""
        from . import qc

        v, q = self.cfg.validation, self.cfg.qc
        clean = read_json(run_dir / "clean.json")
        m = self.bridge.run_module("prep_qc", {
            "prepared": str(self._final(run_dir, plan)), "original": plan["cif"], "plan": plan, "clean": clean,
            "radius": v.binding_site_radius, "water_match": v.versus_original.water_match_distance,
            "clash_overlap": v.clash_allowable_overlap, "gap_site_distance": q.gap_site_distance}, timeout=1800)
        exp = run_dir / "export" / "export.json"
        export = read_json(exp) if exp.is_file() else {}
        items = qc.evaluate(m, read_json(run_dir / "outcheck.json"), export, plan, self.cfg, self.target)
        return {"run": run_dir.name, "measurements": m, **qc.to_dict(items)}

    def run(self) -> dict[str, Any]:
        first = self.runs[self.labels[0]]
        plan = read_json(first / "plan.json")
        out: dict[str, Any] = {
            "target": self.target, "pdb_id": plan["pdb_id"], "generated": utc_now(),
            "reference_for_validation": "original experimental structure and run-to-run reproducibility; "
                                        "NO manual Maestro reference (decision D17)",
            "equivalence_to_manual_maestro_preparation": "not assessed / not claimed",
            "tolerances": self.cfg.validation.model_dump(),
            "force_field": self.cfg.force_field, "reference_ph": self.cfg.reference_ph,
            "runs": {}, "run_to_run": None, "runtime": runtime_info(self.s.project_root),
        }
        for lab, d in self.runs.items():
            p = read_json(d / "plan.json")
            if p["cif_sha256"] != plan["cif_sha256"]:
                raise ValueError(f"run {lab} was prepared from a different input file than {self.labels[0]}")
            prepared = {"path": str(self._final(d, p)), "kind": "prepared"}
            clean = read_json(d / "clean.json")
            original = {"path": p["cif"], "kind": "original", "residue_map": p["residue_map"],
                        "chains": clean["source_chains"], "removed_chains": clean["removed_source_chains"],
                        "keep_distance": self.cfg.cleaning.copy_water_keep_distance}
            cmp = self._compare(original, prepared, p)
            checks, info = evaluate_vs_original(cmp, self.cfg)
            out["runs"][lab] = {"dir": str(d), "versus_original": {"checks": [asdict(c) for c in checks], "info": info,
                                                                  "raw": cmp},
                                "outcheck": {k: v for k, v in read_json(d / "outcheck.json").items() if k != "lines"},
                                "check": {k: v for k, v in read_json(d / "check.json").items() if k != "lines"}}
        if len(self.labels) >= 2:
            a, b = self.labels[0], self.labels[1]
            cmp = self._compare({"path": str(self._final(self.runs[a], plan)), "kind": "prepared"},
                                {"path": str(self._final(self.runs[b], read_json(self.runs[b] / "plan.json"))),
                                 "kind": "prepared"}, plan)
            checks, info = evaluate_run_to_run(cmp, self.cfg)
            out["run_to_run"] = {"a": a, "b": b, "checks": [asdict(c) for c in checks], "info": info, "raw": cmp}
        out["qc"] = self._qc(first, plan)
        all_checks = [c for r in out["runs"].values() for c in r["versus_original"]["checks"]]
        all_checks += out["run_to_run"]["checks"] if out["run_to_run"] else []
        out["n_checks"] = len(all_checks)
        out["n_failed"] = sum(1 for c in all_checks if not c["passed"])
        out["all_checks_passed"] = out["n_failed"] == 0 and out["run_to_run"] is not None
        return out

    def write(self, result: dict[str, Any], out_dir: Path) -> Path:
        out_dir.mkdir(parents=True, exist_ok=True)
        path = out_dir / f"{self.target.lower()}_validation.json"
        write_json(path, result)
        write_json(out_dir / f"{self.target.lower()}_qc.json", result["qc"])
        return path
