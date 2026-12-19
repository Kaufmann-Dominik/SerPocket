"""Pocket similarity score (step 5).

Every residue of the MASP-2 reference pocket (step 3) is compared with the residue the pocket alignment (step 4)
paired it with in another protease:

    seq_i   = clip((B(a_i, b_i) + 4) / (B(a_i, a_i) + 4), 0, 1)        B = BLOSUM62, a = MASP-2, b = partner
    geo_i   = 1                              for d_i <= d0
            = (d_lim - d_i) / (d_lim - d0)   for d0 < d_i < d_lim      d_i = C-alpha distance after the alignment
            = 0                              for d_i >= d_lim          d_lim = correspondence cutoff (3.0 A)
    s_i     = w * seq_i + (1 - w) * geo_i      (s_i = 0 for an unmapped position)
    Score   = (1 / N) * sum_i s_i              N = all reference residues, unmapped ones included

MASP-2 against itself scores 1. The ranking is then recomputed over a full grid of (w, d0) to see which statements
survive the choice of the two parameters.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import numpy as np

from ..align.metrics import blosum, one_letter

# Interaction types of step 3 that qualify a residue for the reference pocket, in display order.
INTERACTION_TYPES = ["hydrogen_bond", "aromatic_hydrogen_bond", "halogen_bond", "salt_bridge", "pi_pi", "cation_pi",
                     "hydrophobic", "vdw_contact"]
THREE = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
         "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
         "Y": "Tyr", "V": "Val"}


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def _f(v: str | None) -> float | None:
    return float(v) if v not in ("", None) else None


def reference_residues(pocket_csv: Path) -> list[dict[str, Any]]:
    """The reference pocket of step 3 (rows with is_reference_pocket = True), in sequence order."""
    out = []
    for r in _rows(pocket_csv):
        if r["is_reference_pocket"] != "True":
            continue
        one = one_letter(r["resname"])
        types = set(r["interaction_types"].split(";"))
        out.append({
            "key": f"{r['chain']}:{r['resnum']}:{r['icode']}", "resnum": int(r["resnum"]), "resname": r["resname"],
            "one": one, "label": f"{THREE.get(one, r['resname'].title())}{r['resnum']}{r['icode']}",
            "chymo": r["chymotrypsin_number"] or None, "min_dist": _f(r["min_heavy_atom_distance"]),
            "types": [t for t in INTERACTION_TYPES if t in types], "blosum_self": blosum(r["resname"], r["resname"]),
        })
    return out


def alignment_cells(align_dir: Path, residues: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], dict]:
    """Targets (with their step-4 metrics) and, per reference residue and target, the aligned partner residue."""
    targets, cells = [], {r["key"]: {} for r in residues}
    for m in _rows(align_dir / "alignment_metrics.csv"):
        t = m["target"]
        targets.append({"id": t, "pdb": m["pdb_id"], "coverage": _f(m["coverage_percent"]),
                        "ca_rmsd_fit": _f(m["ca_rmsd_fit"]), "seq_id": _f(m["sequence_identity_percent"]),
                        "n_outliers": int(m["n_rejected_outliers"])})
        for c in _rows(align_dir / t / "correspondence.csv"):
            k = c["masp2_residue"]
            if k not in cells:
                continue
            if "unmapped" in (c["fit_status"], c["target_residue"]) or not c["blosum62"]:
                cells[k][t] = {"status": "unmapped", "nearest": c["seed_nearest_ca"] or None,
                               "nearest_d": _f(c["seed_nearest_distance"])}
                continue
            cells[k][t] = {"res": c["target_residue"], "resname": c["target_resname"],
                           "one": one_letter(c["target_resname"]), "d": _f(c["final_ca_deviation"]),
                           "bl": int(c["blosum62"]), "status": c["fit_status"], "identical": c["identical"] == "True"}
    for k, row in cells.items():
        missing = [t["id"] for t in targets if t["id"] not in row]
        if missing:
            raise ValueError(f"reference residue {k} has no correspondence row for {missing}")
    return targets, cells


def seq_score(bl: int, bl_self: int) -> float:
    """BLOSUM62 normalised by the self score: a conserved Trp (11) and a conserved Ser (4) both reach 1."""
    return max(0.0, min(1.0, (bl + 4) / (bl_self + 4)))


def geo_score(d: float, d0: float, d_lim: float) -> float:
    """Full credit up to d0 (noise of structure and alignment), then linear down to 0 at d_lim."""
    if d <= d0:
        return 1.0
    if d >= d_lim or d_lim <= d0:
        return 0.0
    return (d_lim - d) / (d_lim - d0)


def position_parts(cell: dict[str, Any], bl_self: int, w: float, d0: float, d_lim: float) -> tuple[float, float]:
    """(w * seq_i, (1 - w) * geo_i); an unmapped position scores 0 on both."""
    if cell.get("status") == "unmapped":
        return 0.0, 0.0
    return w * seq_score(cell["bl"], bl_self), (1.0 - w) * geo_score(cell["d"], d0, d_lim)


def position_score(cell: dict[str, Any], bl_self: int, w: float, d0: float, d_lim: float) -> float:
    return sum(position_parts(cell, bl_self, w, d0, d_lim))


def score_parts(residues: list[dict[str, Any]], target: str, w: float, d0: float, d_lim: float) -> dict[str, Any]:
    """Score of one target and its sequence / geometry share (both already weighted, they add up to the score)."""
    seq = geo = 0.0
    n_unmapped = 0
    for r in residues:
        c = r["cells"][target]
        s, g = position_parts(c, r["blosum_self"], w, d0, d_lim)
        seq, geo = seq + s, geo + g
        n_unmapped += c.get("status") == "unmapped"
    n = len(residues)
    return {"score": (seq + geo) / n, "sequence_part": seq / n, "geometry_part": geo / n, "n_unmapped": n_unmapped}


def similarity(residues: list[dict[str, Any]], target: str, w: float, d0: float, d_lim: float) -> float:
    return score_parts(residues, target, w, d0, d_lim)["score"]


def ranking(residues: list[dict[str, Any]], target_ids: list[str], w: float, d0: float,
            d_lim: float) -> list[tuple[str, float]]:
    """Targets by descending score (ties by id, so the order is deterministic)."""
    out = [(t, similarity(residues, t, w, d0, d_lim)) for t in target_ids]
    out.sort(key=lambda x: (-round(x[1], 12), x[0]))
    return out


def grid(box: dict[str, list[float]], steps: int) -> list[dict[str, float]]:
    """Every combination of `steps` evenly spaced values per parameter, end points included."""
    ws = np.linspace(box["w"][0], box["w"][1], steps)
    ds = np.linspace(box["d0"][0], box["d0"][1], steps)
    return [{"w": float(w), "d0": float(d)} for w in ws for d in ds]


def rank_stability(residues: list[dict[str, Any]], target_ids: list[str], settings: list[dict[str, float]],
                   d_lim: float) -> dict[str, dict[str, Any]]:
    """Best/worst/median rank, share of settings at rank 1, last and median rank, and the score span."""
    acc: dict[str, dict[str, list]] = {t: {"ranks": [], "scores": []} for t in target_ids}
    for p in settings:
        for i, (t, s) in enumerate(ranking(residues, target_ids, p["w"], p["d0"], d_lim), 1):
            acc[t]["ranks"].append(i)
            acc[t]["scores"].append(s)
    n, last = len(settings), len(target_ids)
    out = {}
    for t, v in acc.items():
        med = sorted(v["ranks"])[n // 2]          # a rank, never a half rank (441 settings = odd)
        out[t] = {"best_rank": min(v["ranks"]), "worst_rank": max(v["ranks"]), "median_rank": med,
                  "share_rank1": v["ranks"].count(1) / n, "share_last": v["ranks"].count(last) / n,
                  "share_median": v["ranks"].count(med) / n, "score_min": min(v["scores"]),
                  "score_max": max(v["scores"]), "n_settings": n}
    return out


def pairs_swapped(a: list[str], b: list[str]) -> float:
    """Share of target pairs whose order differs between two rankings (a Kendall distance in [0, 1])."""
    pa, pb = {x: i for i, x in enumerate(a)}, {x: i for i, x in enumerate(b)}
    n = len(a)
    swapped = sum(1 for i in range(n) for j in range(i + 1, n)
                  if (pa[a[i]] - pa[a[j]]) * (pb[a[i]] - pb[a[j]]) < 0)
    return swapped / (n * (n - 1) / 2)


def sensitivity(residues: list[dict[str, Any]], target_ids: list[str], at: dict[str, float],
                box: dict[str, list[float]], d_lim: float) -> list[dict[str, Any]]:
    """One parameter runs from one end of the box to the other, the other stays at its default `at`."""
    def order(p: dict[str, float]) -> list[str]:
        return [t for t, _ in ranking(residues, target_ids, p["w"], p["d0"], d_lim)]

    out = []
    for name in ("w", "d0"):
        lo, hi = {**at, name: box[name][0]}, {**at, name: box[name][1]}
        out.append({"parameter": name, "from": box[name][0], "to": box[name][1],
                    "other_parameter_at": {k: v for k, v in at.items() if k != name},
                    "share_pairs_swapped": pairs_swapped(order(lo), order(hi))})
    return out
