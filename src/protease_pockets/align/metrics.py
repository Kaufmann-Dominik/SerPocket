"""Similarity metrics over the mapped reference positions only (Spec 5.5). No other residue enters any metric."""

from __future__ import annotations

from typing import Any

import numpy as np
from Bio.Align import substitution_matrices
from Bio.SeqUtils import seq1

from .kabsch import apply, deviations
from .structures import Key, Protein, rid, standard_name

_BLOSUM = substitution_matrices.load("BLOSUM62")


def one_letter(resname: str) -> str:
    return seq1(standard_name(resname), custom_map={}, undef_code="X")


def blosum(a: str, b: str) -> int:
    return int(_BLOSUM[one_letter(a)][one_letter(b)])


def pair_metrics(ref: Protein, tgt: Protein, ref_keys: list[Key], tgt_keys: list[Key], fit: dict[str, Any],
                 n_reference: int, cfg: dict[str, Any]) -> dict[str, Any]:
    """Metrics of target onto reference with the final transform ``fit`` (rotation/translation acting on target).

    ``ref_keys``/``tgt_keys`` are the mapped pairs (same order as the fit input); ``n_reference`` is the size of the
    frozen reference set (denominator of coverage and of the distance-bin fractions).
    """
    r, t = np.asarray(fit["rotation"]), np.asarray(fit["translation"])
    bb = list(cfg["metrics"]["backbone_atoms"])
    kept = set(fit["kept"])
    ca_dev = deviations(apply(r, t, tgt.coords(tgt_keys, "CA")), ref.coords(ref_keys, "CA"))
    rows, bb_all, bb_fit, incomplete = [], [], [], []
    for i, (rk, tk) in enumerate(zip(ref_keys, tgt_keys)):
        rn, tn = ref.residues[rk]["resname"], tgt.residues[tk]["resname"]
        row = {"reference": rid(rk), "reference_resname": rn, "target": rid(tk), "target_resname": tn,
               "identical": standard_name(rn) == standard_name(tn), "blosum62": blosum(rn, tn),
               "ca_deviation": float(ca_dev[i]), "in_fit": i in kept, "backbone_rmsd": None}
        if ref.has_atoms(rk, bb) and tgt.has_atoms(tk, bb):
            d = deviations(apply(r, t, np.array([tgt.residues[tk]["atoms"][n] for n in bb])),
                           np.array([ref.residues[rk]["atoms"][n] for n in bb]))
            row["backbone_rmsd"] = float(np.sqrt((d ** 2).mean()))
            bb_all.append(d)
            if i in kept:
                bb_fit.append(d)
        else:
            incomplete.append(rid(tk))
        rows.append(row)
    n = len(rows)

    def _bb(parts: list[np.ndarray]) -> float | None:
        return float(np.sqrt((np.concatenate(parts) ** 2).mean())) if parts else None

    kept_idx = sorted(kept)
    out = {"n_reference": n_reference, "n_mapped": n, "n_missing": n_reference - n,
           "coverage_percent": 100.0 * n / n_reference if n_reference else 0.0,
           "n_fit": len(kept_idx), "n_rejected_outliers": n - len(kept_idx),
           "ca_rmsd_fit": float(np.sqrt((ca_dev[kept_idx] ** 2).mean())) if kept_idx else None,
           "ca_rmsd_all_mapped": float(np.sqrt((ca_dev ** 2).mean())) if n else None,
           "backbone_rmsd_fit": _bb(bb_fit), "backbone_rmsd_all_mapped": _bb(bb_all),
           "backbone_incomplete_residues": incomplete,
           "n_identical": sum(r_["identical"] for r_ in rows),
           "sequence_identity_percent": 100.0 * sum(r_["identical"] for r_ in rows) / n if n else 0.0,
           "blosum62_sum": sum(r_["blosum62"] for r_ in rows),
           "blosum62_mean": sum(r_["blosum62"] for r_ in rows) / n if n else None}
    for b in cfg["metrics"]["distance_bins"]:
        out[f"fraction_within_{b:g}A"] = float((ca_dev <= b).sum()) / n_reference if n_reference else 0.0
    out["positions"] = rows
    return out

