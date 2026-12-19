"""Run mkdssp on a prepared receptor and parse its classic output (D73)."""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Any

import gemmi

from ..align.structures import CAPS, STATE_NAMES


class DSSPError(RuntimeError):
    """mkdssp failed or its output could not be read."""


def mkdssp_version(exe: str) -> str:
    out = subprocess.run([exe, "--version"], capture_output=True, text=True, check=True)
    return (out.stdout or out.stderr).strip().splitlines()[0]


def write_clean_input(atoms: list[dict[str, Any]], out_cif: Path) -> Path:
    """Heavy-atom protein as mmCIF from the receptor atom table (export/atoms_receptor.json, role "protein").

    No hydrogens, no ACE/NMA caps, Schrödinger state names -> standard names; coordinates and numbering (UniProt,
    D22) unchanged. The atom table is used instead of the PDB export: mkdssp rejects the Schrödinger mmCIF export
    (duplicate entity_poly_seq keys), and the 9D40 PDB export lacks the last residues of chain A (Thr440, NMA440A).
    """
    st = gemmi.Structure()
    st.name = out_cif.stem
    st.cell = gemmi.UnitCell(1, 1, 1, 90, 90, 90)
    model = gemmi.Model("1")
    chains: dict[str, gemmi.Chain] = {}
    current: dict[str, Any] = {}
    residues: list[tuple[str, gemmi.Residue]] = []
    for a in atoms:
        if a["role"] != "protein" or a["resname"] in CAPS or a["element"].upper() in ("H", "D"):
            continue
        key = (a["chain"], int(a["resnum"]), a["icode"] or "")
        if current.get("key") != key:
            res = gemmi.Residue()
            res.name = STATE_NAMES.get(a["resname"], a["resname"])
            res.seqid = gemmi.SeqId(key[1], key[2] or " ")
            res.het_flag = "A"
            residues.append((key[0], res))
            current = {"key": key, "res": res}
        atom = gemmi.Atom()
        atom.name = a["name"]
        atom.element = gemmi.Element(a["element"])
        atom.pos = gemmi.Position(float(a["x"]), float(a["y"]), float(a["z"]))
        atom.occ = 1.0
        current["res"].add_atom(atom)
    for chain_id, res in residues:
        if chain_id not in chains:
            chains[chain_id] = gemmi.Chain(chain_id)
        chains[chain_id].add_residue(res)
    for ch in chains.values():
        model.add_chain(ch)
    st.add_model(model)
    # Unique label_seq_id per residue: without it mkdssp merges residues that differ only in the insertion code
    # (FXA light chain Lys0A/Leu0B became one residue).
    for chain in st[0]:
        for i, res in enumerate(chain, start=1):
            res.label_seq = i
    st.setup_entities()
    for ent in st.entities:
        if ent.entity_type == gemmi.EntityType.Polymer:
            sub = next(sc for ch in st[0] for sc in ch.subchains() if sc.subchain_id() in ent.subchains)
            ent.full_sequence = [r.name for r in sub]
    out_cif.parent.mkdir(parents=True, exist_ok=True)
    st.make_mmcif_document().write_file(str(out_cif))
    return out_cif


def run_mkdssp(in_cif: Path, out_dssp: Path, exe: str) -> Path:
    proc = subprocess.run([exe, "--output-format", "dssp", str(in_cif), str(out_dssp)],
                          capture_output=True, text=True)
    if proc.returncode != 0 or not out_dssp.is_file():
        raise DSSPError(f"mkdssp failed on {in_cif} (rc {proc.returncode}): {proc.stderr.strip()}")
    return out_dssp


def _float(text: str) -> float | None:
    v = float(text)
    return None if v == 360.0 else v


def parse_classic(path: Path) -> list[dict[str, Any]]:
    """Residue records of a classic DSSP file; chain-break lines ('!') are skipped."""
    lines = path.read_text().splitlines()
    try:
        start = next(i for i, ln in enumerate(lines) if ln.startswith("  #  RESIDUE")) + 1
    except StopIteration as exc:
        raise DSSPError(f"{path}: no residue section") from exc
    rows: list[dict[str, Any]] = []
    for ln in lines[start:]:
        if len(ln) < 115 or ln[13] == "!":
            continue
        rows.append({
            "chain": ln[11],
            "resnum": int(ln[5:10]),
            "icode": ln[10].strip(),
            "aa": ln[13],
            "dssp8": ln[16].strip() or "-",
            "acc": float(ln[34:38]),
            "phi": _float(ln[103:109]),
            "psi": _float(ln[109:115]),
        })
    if not rows:
        raise DSSPError(f"{path}: no residues parsed")
    return rows


def three_state(dssp8: str, mapping: dict[str, list[str]]) -> str:
    for state, members in mapping.items():
        if dssp8 in members:
            return state
    return "C"
