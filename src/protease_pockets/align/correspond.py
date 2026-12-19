"""Geometric residue correspondence after the coarse seed (D51 step 2).

Each MASP-2 reference C-alpha is assigned to at most one target C-alpha of the target's serine-protease domain by a
minimum-total-distance 1:1 assignment (Hungarian). Assigned pairs farther apart than ``max_distance`` are unmapped;
an unmapped position is never replaced by a neighbouring residue (Spec 5.3).
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.optimize import linear_sum_assignment

from .structures import Key

_FAR = 1.0e6


def assign(ref_keys: list[Key], ref_xyz: np.ndarray, cand_keys: list[Key], cand_xyz: np.ndarray,
           max_distance: float) -> list[dict[str, Any]]:
    """One row per reference key (order kept): ``target`` key or None, ``distance`` to the assigned C-alpha,
    ``nearest`` (closest candidate regardless of assignment) for transparency."""
    d = np.linalg.norm(ref_xyz[:, None, :] - cand_xyz[None, :, :], axis=2)
    cost = np.where(d <= max_distance, d, _FAR)
    rows_i, cols_j = linear_sum_assignment(cost)
    chosen = dict(zip(rows_i.tolist(), cols_j.tolist()))
    out = []
    for i, k in enumerate(ref_keys):
        j = chosen.get(i)
        near = int(np.argmin(d[i]))
        ok = j is not None and d[i, j] <= max_distance
        out.append({"reference": k, "target": cand_keys[j] if ok else None,
                    "distance": float(d[i, j]) if ok else None,
                    "nearest": cand_keys[near], "nearest_distance": float(d[i, near])})
    return out
