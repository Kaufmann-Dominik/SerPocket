"""Phase 4 driver: interactions (Schrödinger) → pockets → outputs → report. One run per target/preparation run."""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any

from ..config import Settings, read_yaml
from ..provenance import runtime_info, sha256_file, utc_now
from ..schrodinger_bridge import Bridge
from . import assemble, chymo_numbering, outputs
from .report import write_report

log = logging.getLogger(__name__)

CONFIG = "pockets/default.yaml"


class PocketRun:
    def __init__(self, settings: Settings, target: str | None = None, label: str = "run1", dry_run: bool = False,
                 figures: bool = True):
        self.s, self.label, self.dry_run, self.figures = settings, label, dry_run, figures
        self.cfg = read_yaml(settings.path(CONFIG))
        self.target = target or settings.check_reference(self.cfg["target"], f"config/{CONFIG}")
        self.prep_dir = settings.data_dir / "prepared" / self.target / label
        self.out = settings.data_dir / "pockets" / self.target
        self.bridge = Bridge(settings.environment.schrodinger, dry_run=dry_run)

    def _inputs(self) -> dict[str, Path]:
        plan = json.loads((self.prep_dir / "plan.json").read_text())
        pdb = plan["pdb_id"]
        return {"prepared": self.prep_dir / f"{self.target}_{pdb}_prepared_{self.label}.maegz",
                "atoms": self.prep_dir / "export" / "atoms_complex.json", "plan": self.prep_dir / "plan.json"}

    def mapping(self, plan: dict[str, Any]) -> dict[int, int]:
        fc = self.cfg["functional"]
        ref_plan = json.loads((self.s.data_dir / "prepared" / fc["reference_target"] / "run1" / "plan.json").read_text())
        if ref_plan["accession"] != fc["reference_accession"]:
            raise ValueError(f"{fc['reference_target']} plan is {ref_plan['accession']}, expected {fc['reference_accession']}")
        seq = plan["uniprot_sequence"]
        if list(plan["sp_domain"]) != list(fc["target_domain"]):
            raise ValueError(f"plan sp_domain {plan['sp_domain']} differs from config target_domain {fc['target_domain']}")
        mp = chymo_numbering.align_domains(ref_plan["uniprot_sequence"], tuple(fc["reference_domain"]), seq,
                                           tuple(fc["target_domain"]))
        chymo_numbering.check_anchors(mp, {int(k): v for k, v in fc["anchors"].items()}, seq,
                                      {int(k): v for k, v in fc["triad_residue_names"].items()})
        return mp

    def structure_files(self, plan: dict[str, Any]) -> list[dict[str, str]]:
        """Existing coordinate files of complex, receptor, ligand (Phase 3 exports) and pocket (this phase)."""
        exp = self.prep_dir / "export"
        stem = f"{self.target}_{plan['pdb_id']}"
        want = [("complex", exp, f"{stem}_complex", ["pdb", "cif"]), ("receptor", exp, f"{stem}_receptor", ["pdb", "cif", "maegz"]),
                ("ligand (prepared)", exp, f"{stem}_ligand_prepared", ["pdb", "cif", "sdf", "mae"]),
                ("ligand (deposited pose)", exp, f"{stem}_ligand_original", ["sdf"]),
                ("pocket (extended residues + ligand)", self.out, "pocket_structure", ["pdb", "cif"])]
        rows = []
        for what, d, base, exts in want:
            for e in exts:
                p = d / f"{base}.{e}"
                if p.is_file():
                    rows.append({"content": what, "path": str(p.relative_to(self.s.project_root))})
        return rows

    def run(self) -> Path:
        inp = self._inputs()
        plan = json.loads(inp["plan"].read_text())
        atoms = json.loads(inp["atoms"].read_text())
        ic = self.cfg["interactions"]
        payload = {"prepared": str(inp["prepared"]), "ligand_resname": plan["ligand"], "hbond": ic["hbond"],
                   "contacts": ic["contacts"], "salt_bridge_cutoff": ic["salt_bridge_cutoff"]}
        result = self.bridge.run_module("pocket_interactions", payload, timeout=900)
        if self.dry_run:
            return self.out
        if result.get("sift_error"):
            log.warning("SIFt failed: %s", result["sift_error"])
        mapping = self.mapping(plan)
        built = assemble.build(atoms, result, self.cfg, mapping)
        self.out.mkdir(parents=True, exist_ok=True)
        ligand = {"resname": plan["ligand"], "chain_resnum": [a for a in atoms if a["role"] == "ligand"][0]["resnum"]}
        meta = {"ligand": ligand, "source_structure": {"pdb_id": plan["pdb_id"], "prepared_file": inp["prepared"].name,
                                                       "preparation_run": self.label},
                "hbond_api_arguments": result["hbond_api_arguments"], "parameters": self.cfg["interactions"],
                "provenance": {"created": utc_now(), "runtime": runtime_info(self.s.project_root),
                               "schrodinger_release": result["schrodinger_release"],
                               "input_sha256": {k: sha256_file(p) for k, p in inp.items()},
                               "config_sha256": self.s.hash_of(CONFIG),
                               "chymotrypsin_alignment": {"reference": self.cfg["functional"]["reference_accession"],
                                                          "n_aligned_positions": len(mapping),
                                                          "anchors_checked": self.cfg["functional"]["anchors"]}}}
        outputs.residues_csv(self.out / "pocket_residues.csv", built, self.cfg)
        pocket_atoms = outputs.atoms_csv(self.out / "pocket_atoms.csv", atoms, built)
        outputs.fingerprint_csv(self.out / "interaction_fingerprint.csv", built, result.get("sift"))
        outputs.interactions_json(self.out / "interactions.json", built, result, meta)
        ref = outputs.reference_yaml(self.out / "pocket_reference.yaml", built, self.cfg, meta)
        struct = outputs.pocket_structure(self.out, atoms, built, f"{self.target}_{plan['pdb_id']}_pocket")
        meta["structure_check"] = struct
        outputs.key_interactions_csv(self.out / "key_interactions.csv", built)
        meta["structure_files"] = self.structure_files(plan)
        report = write_report(self.s, self.target, built, ref, meta, self.cfg, self.out)
        log.info("reference pocket: %d residues; report %s", ref["n_residues"], report)
        self.built, self.meta, self.result, self.plan = built, meta, result, plan
        return self.out
