"""Chymotrypsin-family numbering mapped onto the MASP-2 sequence (Spec 4.3 C).

The mapping comes from a global alignment of the catalytic domains and is checked against anchors (catalytic triad and
the S1 position 189). Equivalent positions in other proteases are never assumed from the number (Spec 4.3, 5.3).
"""

from __future__ import annotations

from Bio import Align
from Bio.Align import substitution_matrices

ONE2THREE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS",
             "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO", "S": "SER", "T": "THR",
             "W": "TRP", "Y": "TYR", "V": "VAL"}


class NumberingError(ValueError):
    """The alignment does not reproduce a required anchor."""


def align_domains(ref_seq: str, ref_range: tuple[int, int], target_seq: str, target_range: tuple[int, int]) -> dict[int, int]:
    """Map reference (chymotrypsin) -> target residue numbers (both 1-based UniProt numbering) for aligned pairs."""
    r0, r1 = ref_range
    t0, t1 = target_range
    a = Align.PairwiseAligner()
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.open_gap_score, a.extend_gap_score = -11, -1
    a.mode = "global"
    best = a.align(ref_seq[r0 - 1:r1], target_seq[t0 - 1:t1])[0]
    mapping: dict[int, int] = {}
    for (rs, re_), (ts, te) in zip(*best.aligned):
        for k in range(re_ - rs):
            mapping[r0 + int(rs) + k] = t0 + int(ts) + k
    return mapping


def check_anchors(mapping: dict[int, int], anchors: dict[int, int], target_seq: str,
                  triad_names: dict[int, str]) -> None:
    for c, t in anchors.items():
        if mapping.get(c) != t:
            raise NumberingError(f"anchor chymotrypsin {c} -> {t} not reproduced (alignment gives {mapping.get(c)})")
    for c, name in triad_names.items():
        t = mapping.get(c)
        got = ONE2THREE.get(target_seq[t - 1]) if t else None
        if got != name:
            raise NumberingError(f"chymotrypsin {c} maps to {t} = {got}, expected {name}")


def label(chymo: int | None, resname: str, resnum: int) -> str:
    return f"{resname.title()}{resnum} (c{chymo})" if chymo is not None else f"{resname.title()}{resnum} (no chymotrypsin equivalent)"
