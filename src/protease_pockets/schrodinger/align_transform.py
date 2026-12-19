"""Prepared complex moved into the MASP-2 frame (D74); runs under ``$SCHRODINGER/run python3``.

The PDB/mmCIF files of Phase 5 carry coordinates only. This module applies the same rigid transform to the
authoritative prepared MAEGZ, so the bond table (bond orders, disulfides, a covalent ligand bond) and all properties
are kept unchanged; only the coordinates move.

Input JSON: ``input`` (MAEGZ), ``output`` (MAEGZ), ``rotation`` (3x3), ``translation`` (3), ``title``, ``frame``;
convention ``x_masp2 = R @ x + t``. Output: atom/bond/disulfide counts before and after, and the protein C-alpha
coordinates in the new frame so that the caller can check them against its own transformed table.
"""

from __future__ import annotations

import numpy as np
from schrodinger import structure

from .prep_common import run_main


def _counts(st) -> dict:
    ss = sum(1 for b in st.bond if b.atom1.pdbname.strip() == "SG" and b.atom2.pdbname.strip() == "SG"
             and b.atom1.element == "S" and b.atom2.element == "S")
    return {"n_atoms": st.atom_total, "n_bonds": len(list(st.bond)), "n_disulfides": ss}


def main(payload: dict) -> dict:
    sts = list(structure.StructureReader(payload["input"]))
    if len(sts) != 1:
        raise ValueError(f"{payload['input']}: expected one structure, found {len(sts)}")
    st = sts[0]
    before = _counts(st)
    r, t = np.array(payload["rotation"], float), np.array(payload["translation"], float)
    xyz = np.array(st.getXYZ(), float)
    st.setXYZ(xyz @ r.T + t)
    st.title = payload["title"]
    st.property["s_pp_frame"] = payload["frame"]
    st.write(payload["output"])
    back = list(structure.StructureReader(payload["output"]))[0]
    after = _counts(back)
    moved = float(np.abs(np.array(back.getXYZ(), float) - (xyz @ r.T + t)).max())
    ca = [{"chain": a.chain, "resnum": a.resnum, "icode": a.inscode.strip(), "xyz": list(map(float, a.xyz))}
          for a in back.atom if a.pdbname.strip() == "CA" and a.element == "C"]
    return {"before": before, "after": after, "write_read_max_difference": moved, "ca": ca}


if __name__ == "__main__":
    run_main(main)
