"""Step 5 driver: pocket similarity score at the defaults, its stability over the (w, d0) grid, CSVs and figures."""

from __future__ import annotations

import csv
import logging
from pathlib import Path
from typing import Any

import yaml

from ..config import Settings, read_yaml
from . import plot, similarity as sim

log = logging.getLogger(__name__)

CONFIG = "score/default.yaml"
ALIGN_CONFIG = "alignment/default.yaml"


def _write_csv(path: Path, rows: list[dict[str, Any]], fields: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 4) if isinstance(v, float) else ("" if v is None else v)) for k, v in r.items()})
    return path


class ScoreRun:
    def __init__(self, settings: Settings):
        self.s = settings
        self.cfg = read_yaml(settings.path(CONFIG))
        self.ref = settings.check_reference(self.cfg["reference_target"], f"config/{CONFIG}")
        acfg = read_yaml(settings.path(ALIGN_CONFIG))
        self.d_lim = float(acfg["correspondence"]["max_ca_distance"])
        self.controls = list(acfg.get("negative_controls") or [])
        root = settings.project_root
        self.pocket_csv = root / self.cfg["pocket_residues"]
        self.pocket_yaml = root / self.cfg["pocket_reference"]
        self.align_dir = root / self.cfg["alignments"]
        self.out = root / self.cfg["output_dir"]
        self.params = {k: float(v) for k, v in self.cfg["defaults"].items()}
        self.box = {k: [float(x) for x in self.cfg["sweep"][k]] for k in ("w", "d0")}
        self.steps = int(self.cfg["sweep"]["steps"])

    def _inputs(self) -> None:
        for path, step in ((self.pocket_csv, 3), (self.pocket_yaml, 3), (self.align_dir / "alignment_metrics.csv", 4)):
            if not path.is_file():
                raise FileNotFoundError(f"{path.relative_to(self.s.project_root)} not found: run step {step} first")

    def load(self) -> tuple[list[dict[str, Any]], list[dict[str, Any]], str]:
        self._inputs()
        residues = sim.reference_residues(self.pocket_csv)
        ref = yaml.safe_load(self.pocket_yaml.read_text())
        if [r["key"] for r in residues] != list(ref["reference_residue_ids"]):
            raise ValueError(f"{self.pocket_csv.name} and {self.pocket_yaml.name} list different reference residues")
        targets, cells = sim.alignment_cells(self.align_dir, residues)
        for r in residues:
            r["cells"] = cells[r["key"]]
        return residues, targets, ref["source_structure"]["pdb_id"]

    def run(self) -> tuple[list[Path], list[dict[str, Any]]]:
        residues, targets, ref_pdb = self.load()
        ids = [t["id"] for t in targets]
        w, d0 = self.params["w"], self.params["d0"]
        by_id = {t["id"]: t for t in targets}

        ranked = sim.ranking(residues, ids, w, d0, self.d_lim)
        default_rank = {t: i for i, (t, _) in enumerate(ranked, 1)}
        score_rows = [{"rank": i, "target": t, "pdb_id": by_id[t]["pdb"],
                       **sim.score_parts(residues, t, w, d0, self.d_lim),
                       "coverage_percent": by_id[t]["coverage"], "ca_rmsd_fit": by_id[t]["ca_rmsd_fit"],
                       "sequence_identity_percent": by_id[t]["seq_id"], "w": w, "d0": d0}
                      for i, (t, _) in enumerate(ranked, 1)]

        partner_rows = []
        for r in residues:
            for t in ids:
                c = r["cells"][t]
                mapped = c["status"] != "unmapped"
                partner_rows.append({
                    "masp2_residue": r["key"], "masp2_label": r["label"], "chymotrypsin_number": r["chymo"],
                    "interaction_types": ";".join(r["types"]), "d_ligand": r["min_dist"], "target": t,
                    "partner_residue": c.get("res") if mapped else c.get("nearest"),
                    "partner_resname": c.get("resname"), "status": c["status"],
                    "ca_distance": c.get("d") if mapped else c.get("nearest_d"), "blosum62": c.get("bl"),
                    "position_score": sim.position_score(c, r["blosum_self"], w, d0, self.d_lim)})

        settings = sim.grid(self.box, self.steps)
        stab = sim.rank_stability(residues, ids, settings, self.d_lim)
        sens = sim.sensitivity(residues, ids, self.params, self.box, self.d_lim)
        stab_rows = [{"target": t, "pdb_id": by_id[t]["pdb"], "rank_at_default": default_rank[t], **stab[t]}
                     for t in sorted(ids, key=lambda x: (stab[x]["median_rank"], default_rank[x]))]
        sens_rows = [{"parameter": x["parameter"], "from": x["from"], "to": x["to"],
                      "other_parameter_at": ";".join(f"{k}={v:g}" for k, v in x["other_parameter_at"].items()),
                      "share_pairs_swapped": x["share_pairs_swapped"]} for x in sens]

        paths = [
            _write_csv(self.out / "pocket_similarity_scores.csv", score_rows,
                       ["rank", "target", "pdb_id", "score", "sequence_part", "geometry_part", "n_unmapped",
                        "coverage_percent", "ca_rmsd_fit", "sequence_identity_percent", "w", "d0"]),
            _write_csv(self.out / "pocket_partners.csv", partner_rows,
                       ["masp2_residue", "masp2_label", "chymotrypsin_number", "interaction_types", "d_ligand",
                        "target", "partner_residue", "partner_resname", "status", "ca_distance", "blosum62",
                        "position_score"]),
            _write_csv(self.out / "ranking_stability.csv", stab_rows,
                       ["target", "pdb_id", "rank_at_default", "best_rank", "worst_rank", "median_rank",
                        "share_rank1", "share_last", "share_median", "score_min", "score_max", "n_settings"]),
            _write_csv(self.out / "ranking_sensitivity.csv", sens_rows,
                       ["parameter", "from", "to", "other_parameter_at", "share_pairs_swapped"]),
        ]
        ordered = [by_id[t] for t, _ in ranked]
        scores = {t: s for t, s in ranked}
        paths += plot.pocket_partners(residues, ordered, scores, self.params, self.d_lim, ref_pdb,
                                      self.out / "pocket_partners")
        paths += plot.ranking_stability(stab, sens, targets, default_rank, self.box, self.steps, self.params,
                                        self.controls, self.out / "ranking_stability")
        return paths, score_rows
