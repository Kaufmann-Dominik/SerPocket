"""Coordinate-based checks of the input structure (runs under ``$SCHRODINGER/run python3``).

Input JSON: ``plan``, ``header_lines`` (text from the mmCIF header, produced in the standard environment).
Writes ``check_structure.txt`` in ``outdir``.
"""

from __future__ import annotations

import os

import numpy as np
from schrodinger import structure
from schrodinger.structutils import analyze

from .prep_common import find_ligand, heavy, min_dist, polymer_residues, run_main, xyz

MIN_HEAVY = {"ALA": 5, "ARG": 11, "ASN": 8, "ASP": 8, "CYS": 6, "GLN": 9, "GLU": 9, "HIS": 10, "ILE": 8, "LEU": 8,
             "LYS": 9, "MET": 8, "PHE": 11, "PRO": 7, "SER": 6, "THR": 7, "TRP": 14, "TYR": 12, "VAL": 7}
MANUAL = """Manual steps that cannot be automated:
  [ ] UniProt / literature: read methods + supplementary, check other PDB entries of the target
  [ ] Electron density of ligand and binding site (RCSB / PDBe 3D view)
  [ ] Decide on post-translational modifications
  [ ] Interpret B-factor hotspots, crystal contacts and alternative positions listed above
  [ ] Compare against further structures and choose the best chain/structure"""


def completeness(st):
    inc = [f"{r.pdbres.strip()}{r.resnum}" for r in polymer_residues(st)
           if r.pdbres.strip() != "GLY" and len(heavy(r)) < MIN_HEAVY.get(r.pdbres.strip(), 0)]
    return ["== Completeness (coordinates) ==",
            f"  residues with missing side-chain atoms: {', '.join(inc) or 'none'}"], inc


def altlocs(st):
    res = set()
    for a in st.atom:
        v = a.property.get("s_pdb_altloc_chars")
        if v and v.strip():
            res.add((a.chain, a.resnum, a.pdbres.strip()))
    return ["== Alternative positions (check visually; prepwizard keeps the highest occupancy) ==",
            f"  {len(res)} residues: " + ", ".join(f"{n}{r}{c}" for c, r, n in sorted(res))], len(res)


def bfactors(st, ligand):
    vals = {(r.chain, r.resnum, r.pdbres.strip()): np.mean([a.property.get("r_m_pdb_tfactor", 0.0) for a in r.atom])
            for r in polymer_residues(st)}
    arr = np.array(list(vals.values()))
    mu, sd = arr.mean(), arr.std()
    L = ["== B-factors (protein residues, mean per residue) ==",
         f"  mean {mu:.1f}  sd {sd:.1f}  min {arr.min():.1f}  max {arr.max():.1f}"]
    hot = sorted(((k, v) for k, v in vals.items() if v > mu + 2 * sd), key=lambda x: -x[1])[:25]
    L.append("  hotspots (> mean + 2 sd): " + (", ".join(f"{k[2]}{k[1]}{k[0]}:{v:.0f}" for k, v in hot) or "none"))
    if ligand is not None:
        lb = np.mean([a.property.get("r_m_pdb_tfactor", 0.0) for a in ligand.atom])
        L.append(f"  ligand {ligand.pdbres.strip()} mean B: {lb:.1f}")
    return L


def contacts(st, ligand, het, radius=6.0, cutoff=4.5):
    L = ["== Crystal mates =="]
    lig_idx = {a.index for a in ligand.atom} if ligand is not None else set()
    pro = [a for a in st.atom if a.atomic_number > 1 and a.index not in lig_idx and a.pdbres.strip() not in het["water"]]
    pxyz = xyz(pro)
    try:
        mates = analyze.generate_crystal_mates(st, radius=radius)[1:]
    except Exception as e:  # noqa: BLE001 - e.g. no CRYST1 information
        return L + [f"  could not generate crystal mates: {e}"]
    cres, lig_hits = {}, 0
    lxyz = xyz([a for a in ligand.atom if a.atomic_number > 1]) if ligand is not None else None
    for m in mates:
        mxyz = xyz([a for a in m.atom if a.atomic_number > 1])
        d = np.linalg.norm(pxyz[:, None] - mxyz[None], axis=2).min(axis=1)
        for a, dist in zip(pro, d):
            if dist < cutoff:
                k = (a.chain, a.resnum, a.pdbres.strip())
                cres[k] = min(dist, cres.get(k, 99))
        if lxyz is not None:
            lig_hits += int((np.linalg.norm(lxyz[:, None] - mxyz[None], axis=2) < cutoff).any())
    L.append(f"  {len(mates)} symmetry mates within {radius} A of the structure")
    L.append(f"  protein residues < {cutoff} A to a mate ({len(cres)}): "
             + ", ".join(f"{n}{r}{c}" for (c, r, n) in sorted(cres, key=lambda k: k[1])))
    if lxyz is not None:
        L.append(f"  ligand in contact with a crystal mate: {'YES - check!' if lig_hits else 'no'}")
        site = {(r.chain, r.resnum) for r in polymer_residues(st) if min_dist(xyz(r.atom), lxyz) < 6.0}
        both = [f"{n}{r}{c}" for (c, r, n) in cres if (c, r) in site]
        L.append("  binding-site residues (< 6 A of ligand) touching a mate: " + (", ".join(both) or "none"))
    return L


def check(payload: dict) -> dict:
    plan, outdir = payload["plan"], payload["outdir"]
    os.makedirs(outdir, exist_ok=True)
    st = next(structure.StructureReader(plan["cif"]))
    sel = {plan["approved_chain"]} if plan.get("copies") else None
    ligand, _ = find_ligand(st, plan["het_groups"], plan["ligand"], chains=sel)
    comp, incomplete = completeness(st)
    alt, n_alt = altlocs(st)
    L = list(payload.get("header_lines", [])) + comp + alt + bfactors(st, ligand) \
        + contacts(st, ligand, plan["het_groups"]) + ["", MANUAL]
    path = os.path.join(outdir, "check_structure.txt")
    with open(path, "w") as fh:
        fh.write("\n".join(L) + "\n")
    return {"report": path, "incomplete_residues": incomplete, "n_altloc_residues": n_alt, "lines": L}


if __name__ == "__main__":
    run_main(check)
