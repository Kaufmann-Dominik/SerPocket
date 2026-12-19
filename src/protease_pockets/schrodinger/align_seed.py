"""Coarse seed for Phase 5 (D51 step 1); runs under ``$SCHRODINGER/run python3``.

The serine-protease domain of the mobile receptor is superimposed onto the reference domain with ska
(``schrodinger.structutils.structalign.StructAlign``, as Maestro's Protein Structure Alignment). ska moves the
coordinates of the mobile domain; the rigid transform is then recovered exactly by a Kabsch fit of the original onto
the moved coordinates (the ``-matrix`` file of the ``structalign`` utility has only three decimals).

The seed only chooses the residue correspondence on the project side; it never enters the final transform.

Input JSON: ``reference`` / ``mobile`` (MAE/MAEGZ), ``reference_residues`` / ``mobile_residues``
(lists of ``[chain, resnum]`` of the domain). Output: ``rotation`` (3x3), ``translation`` (3), convention
``x_ref = R @ x_mob + t``; ska RMSD and score; residual of the rigid recovery; C-alpha coordinates of the mobile domain
(original frame) so that the caller can check that the MAEGZ and its JSON export share one frame.
"""

from __future__ import annotations

import re

import numpy as np
from schrodinger import structure
from schrodinger.structutils.structalign import StructAlign

from .prep_common import run_main


def _domain(st, residues):
    want = {(c, int(n)) for c, n in residues}
    idx = [a.index for a in st.atom if (a.chain, a.resnum) in want and a.inscode.strip() == ""]
    found = {(a.chain, a.resnum) for a in st.atom if a.index in set(idx)}
    missing = sorted(want - found)
    if missing:
        raise ValueError(f"{len(missing)} domain residues not in structure, e.g. {missing[:5]}")
    return st.extract(idx, copy_props=True)


def _kabsch(p: np.ndarray, q: np.ndarray):
    """R, t with q ~ R p + t."""
    pc, qc = p.mean(0), q.mean(0)
    h = (p - pc).T @ (q - qc)
    u, _, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    r = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    t = qc - r @ pc
    res = float(np.sqrt(((p @ r.T + t - q) ** 2).sum(1).mean()))
    return r, t, res


def main(payload: dict) -> dict:
    ref = _domain(structure.StructureReader.read(payload["reference"]), payload["reference_residues"])
    mob = _domain(structure.StructureReader.read(payload["mobile"]), payload["mobile_residues"])
    before = np.array(mob.getXYZ(), dtype=float)
    ca = [{"chain": a.chain, "resnum": a.resnum, "xyz": list(map(float, a.xyz))} for a in mob.atom
          if a.pdbname.strip() == "CA"]
    _, stdout = StructAlign().alignStructure(ref, mob)
    after = np.array(mob.getXYZ(), dtype=float)
    r, t, res = _kabsch(before, after)
    rmsd = re.search(r"RMSD:\s+([\d.]+)", stdout or "")
    score = re.search(r"Alignment Score:\s+([\d.]+)", stdout or "")
    from schrodinger import get_release_name  # noqa: PLC0415
    return {"rotation": r.tolist(), "translation": t.tolist(), "rigid_residual": res,
            "ska_rmsd": float(rmsd.group(1)) if rmsd else None, "ska_score": float(score.group(1)) if score else None,
            "n_reference_atoms": ref.atom_total, "n_mobile_atoms": mob.atom_total, "mobile_ca": ca,
            "ska_stdout": stdout, "schrodinger_release": get_release_name()}


if __name__ == "__main__":
    run_main(main)
