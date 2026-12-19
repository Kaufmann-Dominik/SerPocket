"""Residue identifiers with explicit insertion codes.

Standard library only: imported by both the conda environment and Schrödinger's Python.

Serine proteases are commonly deposited with chymotrypsin numbering and insertion codes
(e.g. thrombin 60A–60D). A residue is therefore always identified by
``(chain, seqnum, icode)`` using the *author* (auth_*) numbering of the PDB entry.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

_RES_RE = re.compile(r"^\s*([A-Za-z0-9]+):(-?\d+)(?::?([A-Za-z]?))?\s*$")


@dataclass(frozen=True, order=True)
class ResidueId:
    chain: str
    seqnum: int
    icode: str = ""

    def __post_init__(self) -> None:
        icode = (self.icode or "").strip()
        if icode in ("?", "."):
            icode = ""
        object.__setattr__(self, "icode", icode)

    @classmethod
    def parse(cls, text: str) -> "ResidueId":
        """Parse ``A:195``, ``A:60A`` or ``A:60:A``."""
        m = _RES_RE.match(text)
        if not m:
            raise ValueError(f"cannot parse residue id {text!r} (expected CHAIN:NUM[ICODE])")
        return cls(m.group(1), int(m.group(2)), m.group(3) or "")

    def __str__(self) -> str:
        return f"{self.chain}:{self.seqnum}{self.icode}"

    @property
    def number_label(self) -> str:
        return f"{self.seqnum}{self.icode}"

    def asl(self) -> str:
        """Schrödinger ASL that matches exactly this residue.

        ``res.num 185`` alone also matches 185A/185B, so the insertion code is always
        constrained (an empty code is matched with ``res.inscode " "``).
        """
        ins = self.icode if self.icode else " "
        return f'(chain.name "{self.chain}" and res.num {self.seqnum} and res.inscode "{ins}")'


def residues_asl(residues: list[ResidueId]) -> str:
    if not residues:
        raise ValueError("empty residue list")
    return " or ".join(r.asl() for r in residues)
