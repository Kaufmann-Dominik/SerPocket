"""Rigid superposition of explicitly paired points (Phase 5, D51/D52). numpy only.

Convention everywhere: ``q ~ R @ p + t`` (``p`` = mobile/target, ``q`` = reference/MASP-2).
"""

from __future__ import annotations

from typing import Any

import numpy as np


def kabsch(p: np.ndarray, q: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Least-squares rotation R (det +1, reflections excluded) and translation t; RMSD of the fitted points."""
    p, q = np.asarray(p, float), np.asarray(q, float)
    if p.shape != q.shape or p.ndim != 2 or p.shape[1] != 3 or len(p) < 3:
        raise ValueError(f"need two equal (n>=3, 3) arrays, got {p.shape} and {q.shape}")
    pc, qc = p.mean(0), q.mean(0)
    h = (p - pc).T @ (q - qc)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T)) or 1.0
    r = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    t = qc - r @ pc
    return r, t, rmsd(apply(r, t, p), q)


def apply(r: np.ndarray, t: np.ndarray, x: np.ndarray) -> np.ndarray:
    return np.asarray(x, float) @ np.asarray(r).T + np.asarray(t)


def deviations(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.linalg.norm(np.asarray(a, float) - np.asarray(b, float), axis=1)


def rmsd(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.sqrt((deviations(a, b) ** 2).mean())) if len(a) else float("nan")


def iterative_fit(p: np.ndarray, q: np.ndarray, factor: float, cycles: int, min_pairs: int,
                  min_cutoff: float = 0.0) -> dict[str, Any]:
    """Kabsch with PyMOL-``super``-like outlier rejection (D52).

    Each cycle fits the kept pairs and rejects those deviating more than ``max(factor x RMSD, min_cutoff)``
    (a pair within ``min_cutoff`` is never an outlier, D56). Stops when nothing is
    rejected, after ``cycles`` rejection cycles, or when a rejection would leave fewer than ``min_pairs`` pairs (that
    rejection is then not applied). The returned transform is the fit on the final kept set.
    """
    p, q = np.asarray(p, float), np.asarray(q, float)
    if len(p) < max(3, min_pairs):
        raise ValueError(f"{len(p)} pairs, at least {max(3, min_pairs)} needed")
    kept = np.arange(len(p))
    history: list[dict[str, Any]] = []
    stop = "converged"
    for cycle in range(cycles + 1):
        r, t, fit_rmsd = kabsch(p[kept], q[kept])
        dev = deviations(apply(r, t, p[kept]), q[kept])
        cutoff = max(factor * fit_rmsd, min_cutoff)
        drop = kept[dev > cutoff]
        history.append({"cycle": cycle, "n_kept": int(len(kept)), "rmsd": fit_rmsd, "cutoff": cutoff,
                        "rejected_now": drop.tolist()})
        if not len(drop):
            break
        if cycle == cycles:
            stop = "max_cycles"
            history[-1]["rejected_now"] = []
            break
        if len(kept) - len(drop) < min_pairs:
            stop = "min_pairs"
            history[-1]["rejected_now"] = []
            break
        kept = kept[dev <= cutoff]
    rejected = sorted(set(range(len(p))) - set(kept.tolist()))
    return {"rotation": r, "translation": t, "rmsd_fit": fit_rmsd, "kept": kept.tolist(), "rejected": rejected,
            "history": history, "stop_reason": stop}
