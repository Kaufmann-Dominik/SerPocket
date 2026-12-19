"""Helpers shared by the preparation modules that run under ``$SCHRODINGER/run python3``.

Only the standard library, numpy and ``schrodinger`` are imported here (no pydantic, no gemmi).
"""

from __future__ import annotations

import argparse
import json
import sys
import traceback
from typing import Any, Callable

import numpy as np

THREE2ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
    "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}
ONE2THREE = {v: k for k, v in THREE2ONE.items() if k != "MSE"}
WATER = {"HOH", "WAT", "H2O", "DOD"}


class PrepError(RuntimeError):
    """A preparation step cannot continue safely (never silently worked around)."""


def run_main(fn: Callable[[dict], dict]) -> None:
    """``--input in.json --output out.json`` wrapper used by every module."""
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    a = ap.parse_args()
    try:
        with open(a.input) as fh:
            payload = json.load(fh)
        result = fn(payload)
    except Exception as exc:  # noqa: BLE001 - reported to the caller as JSON + non-zero exit
        traceback.print_exc()
        print(f"{type(exc).__name__}: {exc}", file=sys.stderr)
        sys.exit(1)
    with open(a.output, "w") as fh:
        json.dump(result, fh, indent=1, default=str)


def is_water(res) -> bool:
    return res.pdbres.strip() in WATER


def is_polymer(res) -> bool:
    return res.isStandardResidue() and not is_water(res)


def polymer_residues(st, chains: set[str] | None = None) -> list:
    return [r for r in st.residue if is_polymer(r) and (chains is None or r.chain in chains)]


def het_residues(st) -> list:
    return [r for r in st.residue if not is_polymer(r)]


def heavy(res) -> list:
    return [a for a in res.atom if a.atomic_number > 1]


def xyz(atoms) -> np.ndarray:
    return np.array([a.xyz for a in atoms])


def min_dist(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2).min())


def classify(het: dict[str, list[str]], resname: str) -> str:
    r = resname.strip().upper()
    if r in het["water"]:
        return "water"
    if r in het["adjuvants"]:
        return "adjuvant"
    if r in het["ions"] or r in het["cofactors"]:
        return "cofactor"
    if r in het.get("glycans", []):
        return "glycan"
    return "unknown"


class PolymerLigand:
    """A peptide/protein ligand (a whole chain) with the attributes of a residue that the preparation code uses."""

    def __init__(self, st, chain: str):
        res = [r for r in st.residue if r.chain == chain and is_polymer(r)]
        if not res:
            raise PrepError(f"peptide ligand chain {chain} not found or empty")
        self.chain = chain
        self.atom = [a for r in res for a in r.atom]
        self.pdbres = f"PEP{len(res)}"
        self.resnum = res[0].resnum
        self.inscode = " "
        self.n_residues = len(res)
        self.is_polymer = True


def find_ligand(st, het: dict[str, list[str]], forced: str | None = None, chains: set[str] | None = None):
    """Primary ligand. ``forced`` = het residue name, or ``<chain>:polypeptide`` for a peptide ligand chain; else the
    largest 'unknown' het. ``chains`` restricts the search to hets labelled with these chains. Returns (ligand, copies)."""
    if forced and forced.endswith(":polypeptide"):
        return PolymerLigand(st, forced.split(":")[0]), 1
    cands = [r for r in het_residues(st)
             if (chains is None or r.chain in chains)
             and (r.pdbres.strip() == forced if forced else classify(het, r.pdbres) == "unknown")]
    if not cands:
        return None, 0
    best = max(cands, key=lambda r: len(heavy(r)))
    same = [r for r in cands if r.pdbres.strip() == best.pdbres.strip()]
    return best, len(same)


def ligand_chain(ligand) -> str | None:
    """Chain id when the ligand is a peptide chain (excluded from the protein comparison), else None."""
    return ligand.chain if getattr(ligand, "is_polymer", False) else None


def residue_label(res) -> str:
    if getattr(res, "is_polymer", False):
        return f"peptide ligand chain {res.chain} ({res.n_residues} residues)"
    return f"{res.pdbres.strip()}{res.resnum}{res.inscode.strip()}{res.chain}"
