"""Coordinate exports (PDB, mmCIF) from the residue-contiguous atom tables written by ``schrodinger.prep_export``.

The Schrödinger mmCIF writer loses the residue of hydrogens that are not stored next to their residue and has no
bond orders, so the files for the alignment (Phase 5) are written here with gemmi and checked by a round trip:
atom count, element, residue and atom identity, coordinates and formal charges must survive. Bond orders and
connectivity are NOT stored in PDB/mmCIF; the prepared MAEGZ stays authoritative for the chemistry (Spec 3.2). For the
MASP-2 frame of Phase 5 a MAEGZ with the full bond table is written as well (``align/maegz.py``, D74).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import gemmi

COORD_TOL = 1.5e-3          # A; coordinates are written with 3 decimals


def build_structure(rows: list[dict], name: str) -> gemmi.Structure:
    st = gemmi.Structure()
    st.name = name
    st.spacegroup_hm = "P 1"
    st.cell = gemmi.UnitCell(1, 1, 1, 90, 90, 90)
    st.add_model(gemmi.Model("1"))
    model = st[0]                      # gemmi copies on add: keep working on the stored objects
    chains: dict[str, gemmi.Chain] = {}
    last: tuple | None = None
    res = None
    for r in rows:
        ch = chains.get(r["chain"])
        if ch is None:
            model.add_chain(r["chain"] or "A")
            ch = model[len(model) - 1]
            chains[r["chain"]] = ch
            last = None
        key = (r["chain"], r["resnum"], r["icode"], r["resname"])
        if key != last:
            res = gemmi.Residue()
            res.name = r["resname"]
            res.seqid = gemmi.SeqId(r["resnum"], r["icode"] or " ")
            res.het_flag = "A" if r["role"] == "protein" else "H"
            ch.add_residue(res)
            res = ch[len(ch) - 1]
            last = key
        a = gemmi.Atom()
        a.name = r["name"]
        a.element = gemmi.Element(r["element"])
        a.pos = gemmi.Position(r["x"], r["y"], r["z"])
        a.occ = 1.0
        a.b_iso = r.get("bfactor", 0.0)
        a.charge = int(r["charge"])
        res.add_atom(a)
    st.setup_entities()
    st.assign_label_seq_id() if hasattr(st, "assign_label_seq_id") else None
    return st


def _flat(st: gemmi.Structure) -> list[tuple]:
    return [(c.name, r.seqid.num, r.seqid.icode.strip(), r.name, a.name, a.element.name.upper(), a.pos.x, a.pos.y,
             a.pos.z, a.charge) for c in st[0] for r in c for a in r]


def round_trip(rows: list[dict], path: Path, fmt: str) -> dict[str, Any]:
    """Read ``path`` back and compare with the table; returns the verdict and every reason for a mismatch."""
    back = gemmi.read_structure(str(path))
    want = [(r["chain"] or "A", r["resnum"], r["icode"], r["resname"], r["name"], r["element"].upper(), r["x"],
             r["y"], r["z"], int(r["charge"])) for r in rows]
    got = _flat(back)
    reasons: list[str] = []
    if len(want) != len(got):
        reasons.append(f"atom count {len(want)} -> {len(got)}")
    ident = coord = charge = 0
    worst = 0.0
    for w, g in zip(want, got):
        if w[:6] != g[:6]:
            ident += 1
        d = max(abs(w[6] - g[6]), abs(w[7] - g[7]), abs(w[8] - g[8]))
        worst = max(worst, d)
        coord += d > COORD_TOL
        charge += w[9] != g[9]
    if ident:
        reasons.append(f"{ident} atoms differ in chain/residue/atom identity")
    if coord:
        reasons.append(f"{coord} atoms moved by more than {COORD_TOL} A")
    if charge and fmt == "mmcif":
        reasons.append(f"{charge} formal charges differ")
    dup = len(want) - len({w[:5] for w in want})
    return {"format": fmt, "file": path.name, "atoms": len(want), "max_coordinate_difference": round(worst, 4),
            "identity_mismatches": ident, "charge_mismatches": None if fmt == "pdb" else charge,
            "duplicate_atom_keys": dup, "faithful_coordinates": not reasons, "reasons": reasons,
            "not_stored": ["bond orders", "connectivity (except what the format implies)"]
                          + (["formal charges (PDB charge column only)"] if fmt == "pdb" else [])}


def pdb_aliases(rows: list[dict]) -> dict[str, str]:
    """PDB residue names have 3 characters; longer names (e.g. a 5-character ligand code) get a unique 3-character alias."""
    names = {r["resname"] for r in rows}
    taken = {n for n in names if len(n) <= 3}
    out: dict[str, str] = {}
    for n in sorted(x for x in names if len(x) > 3):
        cands = [n[:3]] + [f"{n[0]}{i:02d}" for i in range(100)]
        alias = next(c for c in cands if c not in taken)
        taken.add(alias)
        out[n] = alias
    return out


def write_all(outdir: Path, prefix: str, kinds: dict[str, str]) -> dict[str, Any]:
    """Write PDB + mmCIF for every ``atoms_<kind>.json`` table; ``kinds`` maps table name -> file suffix."""
    result: dict[str, Any] = {}
    for kind, suffix in kinds.items():
        rows = json.loads((outdir / f"atoms_{kind}.json").read_text())
        st = build_structure(rows, f"{prefix}_{suffix}")
        pdb, cif = outdir / f"{prefix}_{suffix}.pdb", outdir / f"{prefix}_{suffix}.cif"
        alias = pdb_aliases(rows)
        prows = [{**r, "resname": alias.get(r["resname"], r["resname"])} for r in rows]
        build_structure(prows, f"{prefix}_{suffix}").write_pdb(str(pdb))
        st.make_mmcif_document().write_file(str(cif))
        result[suffix] = {"pdb": round_trip(prows, pdb, "pdb"), "mmcif": round_trip(rows, cif, "mmcif")}
        if alias:
            result[suffix]["pdb"]["residue_name_aliases"] = alias     # PDB only; the mmCIF keeps the full names
    return result
