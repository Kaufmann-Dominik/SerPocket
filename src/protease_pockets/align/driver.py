"""Phase 5 driver: seed (Schrödinger ska) -> nearest-C-alpha correspondence -> pocket-only Kabsch refinement ->
metrics, QC, matrices, outputs, report (D49-D54)."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np

from ..config import Settings, read_yaml
from ..provenance import runtime_info, sha256_file, utc_now
from ..schrodinger_bridge import Bridge
from . import correspond, maegz, matrices, outputs, qc
from .kabsch import apply, iterative_fit
from .metrics import pair_metrics
from .report import write_report
from .structures import Key, Protein, load, parse_rid, rid

log = logging.getLogger(__name__)

CONFIG = "alignment/default.yaml"


def _domain_list(p: Protein) -> list[list[Any]]:
    keys = [k for k in p.domain_keys() if k[2] == ""]
    if len(keys) != len(p.domain_keys()):
        raise ValueError(f"{p.target}: insertion codes inside the SP domain are not supported by the seed")
    return [[k[0], k[1]] for k in keys]


class AlignRun:
    def __init__(self, settings: Settings, label: str | None = None, dry_run: bool = False):
        self.s, self.dry_run = settings, dry_run
        self.cfg = read_yaml(settings.path(CONFIG))
        self.label = label or self.cfg["preparation_run"]
        self.ref_target = settings.check_reference(self.cfg["reference"]["target"], f"config/{CONFIG}")
        self.out = settings.data_dir / "alignments"
        self.bridge = Bridge(settings.environment.schrodinger, dry_run=dry_run)
        self.ref_yaml_path = settings.project_root / self.cfg["reference"]["pocket_reference"]

    def targets(self) -> list[str]:
        return [t.id for t in self.s.targets.targets if t.id != self.ref_target]

    def seed(self, ref: Protein, tgt: Protein) -> dict[str, Any]:
        res = self.bridge.run_module("align_seed", {
            "reference": str(ref.receptor_maegz.resolve()), "mobile": str(tgt.receptor_maegz.resolve()),
            "reference_residues": _domain_list(ref), "mobile_residues": _domain_list(tgt)}, timeout=900)
        if self.dry_run:
            return res
        if res["rigid_residual"] > self.cfg["seed"]["max_rigid_residual"]:
            raise qc.AlignmentQCError(f"{tgt.target}: seed transform not rigid ({res['rigid_residual']:.3g} A)")
        frame = max(float(np.abs(np.array(c["xyz"]) - np.array(tgt.residues[(c["chain"], c["resnum"], "")]["atoms"]["CA"])).max())
                    for c in res["mobile_ca"])
        if frame > 1.5e-3:
            raise qc.AlignmentQCError(f"{tgt.target}: MAEGZ and atoms_receptor.json differ by {frame:.3g} A")
        res["frame_check_max_difference"] = frame
        res.pop("mobile_ca")
        return res

    def align_target(self, ref: Protein, tgt: Protein, frozen: list[str], seed: dict[str, Any]) -> dict[str, Any]:
        ref_keys = [parse_rid(i) for i in frozen]
        ref_ca = ref.coords(ref_keys, "CA")
        cands = [k for k in tgt.domain_keys() if "CA" in tgt.residues[k]["atoms"]]
        r0, t0 = np.array(seed["rotation"]), np.array(seed["translation"])
        cmax = self.cfg["correspondence"]["max_ca_distance"]
        assigned = correspond.assign(ref_keys, ref_ca, cands, apply(r0, t0, tgt.coords(cands, "CA")), cmax)
        pairs = [(a["reference"], a["target"]) for a in assigned if a["target"] is not None]
        rk, tk = [p[0] for p in pairs], [p[1] for p in pairs]
        p_xyz, q_xyz = tgt.coords(tk, "CA"), ref.coords(rk, "CA")
        f = self.cfg["fit"]
        fit = iterative_fit(p_xyz, q_xyz, f["outlier_factor"], f["cycles"], f["min_pairs"], f["min_outlier_distance"])
        fit_atoms = [{"reference": rid(rk[i]), "target": rid(tk[i]), "atom": "CA"} for i in fit["kept"]]
        checks = qc.check_alignment(frozen, ref, tgt, pairs, fit, fit_atoms, self.cfg)
        checks["independence"] = qc.independence(p_xyz, q_xyz, fit, self.cfg)
        # re-check (no re-assignment): would the nearest-C-alpha assignment change in the final frame?
        again = correspond.assign(ref_keys, ref_ca, cands, apply(fit["rotation"], fit["translation"],
                                                                 tgt.coords(cands, "CA")), cmax)
        changed = [{"reference": rid(a["reference"]), "seed": rid(a["target"]) if a["target"] else None,
                    "final": rid(b["target"]) if b["target"] else None}
                   for a, b in zip(assigned, again) if a["target"] != b["target"]]
        checks["assignment_changes_after_refinement"] = changed
        m = pair_metrics(ref, tgt, rk, tk, fit, len(frozen), self.cfg)
        return {"target": tgt.target, "pdb_id": tgt.pdb_id, "assignment": assigned, "pairs": pairs, "fit": fit,
                "fit_atoms": fit_atoms, "metrics": m, "qc": checks, "seed": seed}

    def run(self) -> Path:
        frozen_yaml = read_yaml(self.ref_yaml_path)
        frozen = qc.frozen_reference(frozen_yaml)
        ref = load(self.s.data_dir, self.ref_target, self.cfg["reference"]["preparation_run"])
        if frozen_yaml["target"] != self.ref_target or frozen_yaml["source_structure"]["pdb_id"] != ref.pdb_id:
            raise qc.AlignmentQCError("pocket_reference.yaml does not belong to the reference structure")
        proteins: dict[str, Protein] = {self.ref_target: ref}
        results: dict[str, dict[str, Any]] = {}
        for t in self.targets():
            tgt = load(self.s.data_dir, t, self.label)
            seed = self.seed(ref, tgt)
            if self.dry_run:
                continue
            res = self.align_target(ref, tgt, frozen, seed)
            m = res["metrics"]
            log.info("%s: mapped %d/%d, fit %d, CA RMSD fit %.2f / all %.2f A", t, m["n_mapped"], m["n_reference"],
                     m["n_fit"], m["ca_rmsd_fit"], m["ca_rmsd_all_mapped"])
            proteins[t], results[t] = tgt, res
        if self.dry_run:
            return self.out
        maps = {self.ref_target: {i: parse_rid(i) for i in frozen}}
        for t, res in results.items():
            mp: dict[str, Key | None] = {i: None for i in frozen}
            mp.update({rid(r): k for r, k in res["pairs"]})
            maps[t] = mp
        mats = matrices.build(proteins, maps, frozen, self.cfg)
        meta = {"created": utc_now(), "runtime": runtime_info(self.s.project_root),
                "schrodinger_release": next(iter(results.values()))["seed"].get("schrodinger_release"),
                "config_sha256": self.s.hash_of(CONFIG),
                "pocket_reference": {"path": str(self.ref_yaml_path.relative_to(self.s.project_root)),
                                     "sha256": sha256_file(self.ref_yaml_path), "n_residues": len(frozen)},
                "input_sha256": {t: {"receptor_atoms": sha256_file(p.prep_dir / "export" / "atoms_receptor.json"),
                                     "receptor_maegz": sha256_file(p.receptor_maegz),
                                     "complex_atoms": sha256_file(p.complex_atoms_path)}
                                 for t, p in proteins.items()},
                "preparation_run": self.label, "negative_controls": self.cfg["negative_controls"]}
        self.out.mkdir(parents=True, exist_ok=True)
        frame = f"MASP2 {ref.pdb_id}"
        files = {}
        for t, res in results.items():
            (self.out / t).mkdir(parents=True, exist_ok=True)
            mz = maegz.write_aligned_maegz(self.bridge, self.out / t, proteins[t], res["fit"]["rotation"],
                                           res["fit"]["translation"], frame)
            files[t] = outputs.write_target(self.out / t, ref, proteins[t], res, frozen, meta, mz)
        outputs.write_global(self.out, ref, frozen, results, mats, meta, files)
        report = write_report(self.s, ref, frozen, results, mats, meta, files, self.cfg)
        log.info("Phase 5 report: %s", report)
        self.results, self.matrices, self.meta = results, mats, meta
        return self.out

    def retrofit_maegz(self) -> Path:
        """Only the MAEGZ in the MASP-2 frame, from the transforms in the existing ``alignment.json`` files."""
        ref = load(self.s.data_dir, self.ref_target, self.cfg["reference"]["preparation_run"])
        proteins = {t: load(self.s.data_dir, t, self.label) for t in self.targets()}
        return maegz.retrofit(self.bridge, self.out, proteins, f"MASP2 {ref.pdb_id}")
