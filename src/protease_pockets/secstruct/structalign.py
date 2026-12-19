"""Structure-based residue alignment of each SP domain onto MASP-2 (D73), for the figures.

The superposition is the global seed of Phase 5 (Schrödinger ska of the SP domain onto MASP-2, rotation and
translation in data/alignments/<T>/alignment.json, convention x_masp2 = R @ x_target + t). The ska text alignment is
not used: ska drops histidines in Schrödinger state names (HIP/HIE/HID) from its sequence lines. Instead, residues are
aligned in sequence order by dynamic programming on the C-alpha distances after that superposition, with the TM-score
kernel 1 / (1 + (d/d0)^2) as match score and an affine gap penalty (as TM-align). Residues without C-alpha are kept as
unaligned at their sequence position.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

Key = tuple[str, int, str]


def seed_transform(alignment_json: Path) -> tuple[np.ndarray, np.ndarray]:
    seed = json.loads(alignment_json.read_text())["seed"]
    return np.array(seed["rotation"], float), np.array(seed["translation"], float)


def align_ca(ref_xyz: np.ndarray, tgt_xyz: np.ndarray, d0: float = 3.0, gap_open: float = -0.6,
             gap_extend: float = 0.0) -> list[tuple[int | None, int | None]]:
    """Global alignment of two C-alpha traces (already superposed) in sequence order (Gotoh, affine gaps).

    Returns the path as (i, j) pairs; None marks a gap on that side. End gaps are free.
    """
    n, m = len(ref_xyz), len(tgt_xyz)
    d = np.linalg.norm(ref_xyz[:, None, :] - tgt_xyz[None, :, :], axis=2)
    s = 1.0 / (1.0 + (d / d0) ** 2)
    NEG = -1e9
    M = np.full((n + 1, m + 1), NEG)
    X = np.full((n + 1, m + 1), NEG)      # gap in target (ref residue unmatched), moves i
    Y = np.full((n + 1, m + 1), NEG)      # gap in reference (target residue unmatched), moves j
    M[0, 0] = 0.0
    X[1:, 0] = 0.0                         # free end gaps
    Y[0, 1:] = 0.0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            M[i, j] = s[i - 1, j - 1] + max(M[i - 1, j - 1], X[i - 1, j - 1], Y[i - 1, j - 1])
            X[i, j] = max(M[i - 1, j] + gap_open, X[i - 1, j] + gap_extend, Y[i - 1, j] + gap_open)
            Y[i, j] = max(M[i, j - 1] + gap_open, Y[i, j - 1] + gap_extend, X[i, j - 1] + gap_open)
    # free end gaps: best cell on the last row or column
    best, (i, j), state = NEG, (n, m), "M"
    for (ii, jj) in [(n, jj) for jj in range(m + 1)] + [(ii, m) for ii in range(n + 1)]:
        for st, mat in (("M", M), ("X", X), ("Y", Y)):
            if mat[ii, jj] > best:
                best, (i, j), state = mat[ii, jj], (ii, jj), st
    path: list[tuple[int | None, int | None]] = []
    path += [(None, jj) for jj in range(m - 1, j - 1, -1)]
    path += [(ii, None) for ii in range(n - 1, i - 1, -1)]
    while i > 0 and j > 0:
        if state == "M":
            path.append((i - 1, j - 1))
            prev = max((M[i - 1, j - 1], "M"), (X[i - 1, j - 1], "X"), (Y[i - 1, j - 1], "Y"))
            state = prev[1]
            i, j = i - 1, j - 1
        elif state == "X":
            path.append((i - 1, None))
            cand = [(M[i - 1, j] + gap_open, "M"), (X[i - 1, j] + gap_extend, "X"), (Y[i - 1, j] + gap_open, "Y")]
            state = max(cand)[1]
            i -= 1
        else:
            path.append((None, j - 1))
            cand = [(M[i, j - 1] + gap_open, "M"), (Y[i, j - 1] + gap_extend, "Y"), (X[i, j - 1] + gap_open, "X")]
            state = max(cand)[1]
            j -= 1
    path += [(ii, None) for ii in range(i - 1, -1, -1)]
    path += [(None, jj) for jj in range(j - 1, -1, -1)]
    path.reverse()
    return path


def pairwise(ref_rows: list[dict[str, Any]], ref_res: dict[Key, Any], tgt_rows: list[dict[str, Any]],
             tgt_res: dict[Key, Any], R: np.ndarray, t: np.ndarray) -> list[dict[str, Any]]:
    """Alignment of the rows (dicts with chain/resnum/icode, in sequence order) of target onto reference.

    Returns one entry per alignment column: {"ref": index or None, "tgt": index or None, "d": C-alpha distance or None}.
    """
    def key(r: dict[str, Any]) -> Key:
        return r["chain"], int(r["resnum"]), r["icode"]

    def ca_idx(rows: list[dict[str, Any]], res: dict[Key, Any]) -> list[int]:
        return [i for i, r in enumerate(rows) if "CA" in res.get(key(r), {}).get("atoms", {})]

    ri, ti = ca_idx(ref_rows, ref_res), ca_idx(tgt_rows, tgt_res)
    rx = np.array([ref_res[key(ref_rows[i])]["atoms"]["CA"] for i in ri], float)
    tx = np.array([tgt_res[key(tgt_rows[i])]["atoms"]["CA"] for i in ti], float) @ R.T + t
    core = align_ca(rx, tx)
    cols: list[dict[str, Any]] = []
    for a, b in core:
        ra = ri[a] if a is not None else None
        tb = ti[b] if b is not None else None
        d = float(np.linalg.norm(rx[a] - tx[b])) if a is not None and b is not None else None
        cols.append({"ref": ra, "tgt": tb, "d": d})
    # residues without C-alpha: insert as unaligned right after their sequence predecessor
    for side, all_n, have in (("ref", len(ref_rows), set(ri)), ("tgt", len(tgt_rows), set(ti))):
        for idx in sorted(set(range(all_n)) - have):
            pos = next((k + 1 for k in range(len(cols) - 1, -1, -1)
                        if cols[k][side] is not None and cols[k][side] < idx), 0)
            cols.insert(pos, {"ref": idx if side == "ref" else None, "tgt": idx if side == "tgt" else None,
                              "d": None})
    return cols
