"""Prepared complex in the MASP-2 frame as MAEGZ, with its full bond table (D74).

The PDB/mmCIF files of Phase 5 are built from atom tables and carry no connectivity. Here the same rigid transform is
applied to the authoritative prepared MAEGZ under Schrödinger; disulfides, bond orders and a covalent ligand bond are
kept (the covalent bond is NOT cut, unlike the PDB/mmCIF exports, D32). The result is checked against the project's
own transformed C-alpha coordinates.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from ..provenance import sha256_file, utc_now
from .kabsch import apply
from .qc import AlignmentQCError
from .structures import Protein

FRAME_TOL = 1.5e-3          # A, as the MAEGZ / atom table frame check of the seed


def frame_check(tgt: Protein, ca: list[dict[str, Any]], r: np.ndarray, t: np.ndarray) -> float:
    """Largest deviation between the MAEGZ C-alphas and the transformed C-alphas of ``tgt`` (all protein residues)."""
    got = {(c["chain"], int(c["resnum"]), c["icode"]): c["xyz"] for c in ca}
    keys = [k for k, res in tgt.residues.items() if "CA" in res["atoms"]]
    missing = [k for k in keys if k not in got]
    if missing or not keys:
        raise AlignmentQCError(f"{tgt.target}: {len(missing)} C-alphas of the receptor not in the MAEGZ, e.g. {missing[:3]}")
    want = apply(r, t, tgt.coords(keys, "CA"))
    return float(np.abs(np.array([got[k] for k in keys], float) - want).max())


def write_aligned_maegz(bridge, outdir: Path, tgt: Protein, r: Any, t: Any, frame: str) -> dict[str, Any]:
    r, t = np.asarray(r, float), np.asarray(t, float)
    stem = f"{tgt.target}_{tgt.pdb_id}_in_MASP2_frame"
    out = outdir / f"{stem}.maegz"
    res = bridge.run_module("align_transform", {
        "input": str(tgt.prepared_maegz.resolve()), "output": str(out.resolve()), "rotation": r.tolist(),
        "translation": t.tolist(), "title": stem, "frame": frame}, timeout=600)
    if res.get("dry_run"):
        return {"file": out.name, "dry_run": True}
    if res["before"] != res["after"]:
        raise AlignmentQCError(f"{tgt.target}: MAEGZ changed chemically on transform {res['before']} -> {res['after']}")
    dev = frame_check(tgt, res["ca"], r, t)
    if dev > FRAME_TOL or res["write_read_max_difference"] > FRAME_TOL:
        raise AlignmentQCError(f"{tgt.target}: transformed MAEGZ off the MASP-2 frame by {dev:.3g} A")
    return {"file": out.name, "source": str(tgt.prepared_maegz), "source_sha256": sha256_file(tgt.prepared_maegz),
            "sha256": sha256_file(out), **res["after"], "frame_check_max_difference": round(dev, 6)}


def retrofit(bridge, out: Path, proteins: dict[str, Protein], frame: str) -> Path:
    """Write the MAEGZ for every target from the transform already stored in its ``alignment.json``."""
    entries = {}
    for t, tgt in proteins.items():
        tr = json.loads((out / t / "alignment.json").read_text())["transformation"]
        entries[t] = write_aligned_maegz(bridge, out / t, tgt, tr["rotation"], tr["translation"], frame)
    path = out / "maegz_manifest.json"
    path.write_text(json.dumps({"created": utc_now(), "frame": frame, "convention": "x_masp2 = R @ x + t",
                                "transform_source": "<T>/alignment.json (unchanged)", "targets": entries},
                               indent=1) + "\n")
    return path
