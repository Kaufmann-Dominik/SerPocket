"""Spec 5.6 checks for every alignment. Any failure raises ``AlignmentQCError``; nothing is accepted silently."""

from __future__ import annotations

from typing import Any

import numpy as np

from .kabsch import apply, iterative_fit
from .structures import Key, Protein, rid


class AlignmentQCError(RuntimeError):
    pass


def frozen_reference(ref_yaml: dict[str, Any]) -> list[str]:
    """The frozen MASP-2 list; must be marked frozen, unique and identical to the residue table."""
    ids = list(ref_yaml["reference_residue_ids"])
    if ref_yaml.get("frozen") is not True:
        raise AlignmentQCError("pocket_reference.yaml is not marked frozen")
    if len(set(ids)) != len(ids):
        raise AlignmentQCError("duplicate ids in reference_residue_ids")
    if [r["id"] for r in ref_yaml["residues"]] != ids:
        raise AlignmentQCError("reference_residue_ids and residues[].id differ")
    return ids


def check_alignment(frozen: list[str], ref: Protein, tgt: Protein, pairs: list[tuple[Key, Key]],
                    fit: dict[str, Any], fit_atom_ids: list[dict[str, str]], cfg: dict[str, Any]) -> dict[str, Any]:
    used_ref = [rid(r) for r, _ in pairs]
    if not set(used_ref) <= set(frozen):
        raise AlignmentQCError(f"{tgt.target}: reference residues outside the frozen list: "
                               f"{sorted(set(used_ref) - set(frozen))}")
    if len(set(used_ref)) != len(used_ref):
        raise AlignmentQCError(f"{tgt.target}: a reference residue is used twice")
    used_tgt = [t for _, t in pairs]
    if len(set(used_tgt)) != len(used_tgt):
        raise AlignmentQCError(f"{tgt.target}: a target residue is used twice")
    lo, hi = tgt.sp_domain
    outside = [rid(t) for t in used_tgt if not lo <= t[1] <= hi]
    if outside:
        raise AlignmentQCError(f"{tgt.target}: target residues outside the SP domain: {outside}")
    allowed_atoms = set(cfg["fit"]["atoms"])
    pair_ids = {(rid(r), rid(t)) for r, t in pairs}
    for a in fit_atom_ids:
        if a["atom"] not in allowed_atoms or (a["reference"], a["target"]) not in pair_ids:
            raise AlignmentQCError(f"{tgt.target}: fit atom {a} is not a {sorted(allowed_atoms)} atom of a pair")
    # every fit coordinate comes from protein-role atoms (Protein.atoms is filtered); verify nothing else slipped in
    for prot, keys in ((ref, [r for r, _ in pairs]), (tgt, used_tgt)):
        missing = [rid(k) for k in keys if k not in prot.residues]
        if missing:
            raise AlignmentQCError(f"{prot.target}: residues not among protein atoms: {missing}")
    if any(a["role"] != "protein" for a in tgt.atoms + ref.atoms):
        raise AlignmentQCError("non-protein atom in the fitting atom pool")
    missing_ref = [i for i in frozen if i not in set(used_ref)]
    return {"reference_subset_of_frozen": True, "complete": not missing_ref, "missing_reference_residues": missing_ref,
            "unique_pairs": True, "fit_atoms_only": sorted(allowed_atoms), "ligand_atoms_in_fit": 0,
            "target_residues_in_sp_domain": True}


def independence(p: np.ndarray, q: np.ndarray, fit: dict[str, Any], cfg: dict[str, Any]) -> dict[str, Any]:
    """The final transform depends on the paired coordinates only: refitting the stored pairs, and refitting after a
    random rigid motion of the target, must place every target point identically (Spec 5.4)."""
    f = cfg["fit"]
    tol = float(cfg["qc"]["independence_tolerance"])
    rng = np.random.default_rng(int(cfg["qc"]["random_seed"]))
    a, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    a *= np.sign(np.linalg.det(a))
    b = rng.normal(scale=50.0, size=3)
    moved = apply(a, b, p)
    again = iterative_fit(p, q, f["outlier_factor"], f["cycles"], f["min_pairs"], f["min_outlier_distance"])
    rot = iterative_fit(moved, q, f["outlier_factor"], f["cycles"], f["min_pairs"], f["min_outlier_distance"])
    ref_pos = apply(fit["rotation"], fit["translation"], p)
    d1 = float(np.abs(apply(again["rotation"], again["translation"], p) - ref_pos).max())
    d2 = float(np.abs(apply(rot["rotation"], rot["translation"], moved) - ref_pos).max())
    same_sets = again["kept"] == fit["kept"] == rot["kept"]
    ok = d1 <= tol and d2 <= tol and same_sets
    if not ok:
        raise AlignmentQCError(f"independence test failed: refit {d1:.2e}, rotated {d2:.2e}, same kept={same_sets}")
    return {"refit_max_difference": d1, "random_motion_max_difference": d2, "same_kept_set": same_sets,
            "tolerance": tol, "passed": ok}
