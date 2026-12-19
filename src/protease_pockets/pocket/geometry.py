"""Distance-based pockets (Spec 4.3 A/B, 4.4); pure numpy, no Schrödinger.

A residue belongs to a pocket if a **heavy** atom of the residue lies within the cutoff of a heavy atom of the ligand
(inclusive). Only residues with role ``protein`` are considered (no water, ions, ligand).
"""

from __future__ import annotations

from typing import Any, Iterable

import numpy as np

ResKey = tuple[str, int, str]  # chain, resnum, insertion code


def res_key(row: dict[str, Any]) -> ResKey:
    return (row["chain"], int(row["resnum"]), row.get("icode") or "")


def is_heavy(row: dict[str, Any]) -> bool:
    return row["element"].upper() not in ("H", "D")


def min_distances(atoms: list[dict[str, Any]]) -> dict[ResKey, dict[str, Any]]:
    """Per protein residue: name, minimum heavy-atom distance to the ligand and the closest atom pair."""
    lig = [a for a in atoms if a["role"] == "ligand" and is_heavy(a)]
    if not lig:
        raise ValueError("no ligand heavy atoms in the atom table")
    lx = np.array([[a["x"], a["y"], a["z"]] for a in lig])
    out: dict[ResKey, dict[str, Any]] = {}
    for a in atoms:
        if a["role"] != "protein" or not is_heavy(a):
            continue
        d = np.linalg.norm(lx - np.array([a["x"], a["y"], a["z"]]), axis=1)
        j = int(d.argmin())
        k = res_key(a)
        cur = out.get(k)
        if cur is None or d[j] < cur["min_distance"]:
            out[k] = {"resname": a["resname"], "min_distance": float(d[j]), "protein_atom": a["name"],
                      "ligand_atom": lig[j]["name"]}
    return out


def pocket(mind: dict[ResKey, dict[str, Any]], cutoff: float) -> list[ResKey]:
    return sorted(k for k, v in mind.items() if v["min_distance"] <= cutoff)


def sensitivity(mind: dict[ResKey, dict[str, Any]], cutoffs: Iterable[float], reference_cutoff: float) -> dict[str, Any]:
    """Pocket size per cutoff, Jaccard index against the reference cutoff, residues present at every cutoff."""
    cuts = sorted(set(cutoffs) | {reference_cutoff})
    sets = {c: set(pocket(mind, c)) for c in cuts}
    ref = sets[reference_cutoff]
    core = set.intersection(*sets.values())
    union = set.union(*sets.values())
    rows = [{"cutoff": c, "n_residues": len(sets[c]),
             "jaccard_vs_reference": round(len(sets[c] & ref) / len(sets[c] | ref), 4),
             "added_vs_reference": sorted(sets[c] - ref), "lost_vs_reference": sorted(ref - sets[c])} for c in cuts]
    return {"cutoffs": cuts, "reference_cutoff": reference_cutoff, "rows": rows, "core": sorted(core),
            "union": sorted(union), "variable": sorted(union - core),
            "fraction_stable": round(len(core) / len(union), 4) if union else None}
