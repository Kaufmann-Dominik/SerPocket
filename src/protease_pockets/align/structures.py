"""Phase 3 exports as input for Phase 5: residue-resolved protein atoms in UniProt numbering (D22).

Only atoms with ``role == "protein"`` are ever used for correspondence and fitting; ligands (incl. the MASP-1 peptide
inhibitor, D24), waters and hets are excluded here, before any geometry is computed.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

Key = tuple[str, int, str]          # chain, resnum (UniProt), icode

# Terminal caps added by the preparation (D25, origin "cap"); not residues of the protease domain
CAPS = {"ACE", "NMA"}

# Schrödinger protonation/state names -> standard residue names (for identity and BLOSUM only)
STATE_NAMES = {"HIP": "HIS", "HID": "HIS", "HIE": "HIS", "ASH": "ASP", "GLH": "GLU", "CYX": "CYS", "CYM": "CYS",
               "LYN": "LYS", "ARN": "ARG", "TYM": "TYR"}


def rid(k: Key) -> str:
    return f"{k[0]}:{k[1]}:{k[2]}"


def parse_rid(text: str) -> Key:
    chain, num, icode = (text.split(":") + [""])[:3]
    return chain, int(num), icode


def standard_name(resname: str) -> str:
    return STATE_NAMES.get(resname, resname)


@dataclass
class Protein:
    target: str
    pdb_id: str
    prep_dir: Path
    plan: dict[str, Any]
    atoms: list[dict[str, Any]]                       # atoms_receptor.json, protein role only
    residues: dict[Key, dict[str, Any]] = field(default_factory=dict)   # key -> {resname, atoms: {name: xyz}}

    @property
    def sp_domain(self) -> tuple[int, int]:
        lo, hi = self.plan["sp_domain"]
        return int(lo), int(hi)

    def domain_keys(self) -> list[Key]:
        lo, hi = self.sp_domain
        return [k for k, r in self.residues.items() if lo <= k[1] <= hi and r["resname"] not in CAPS]

    def coords(self, keys: list[Key], name: str) -> np.ndarray:
        return np.array([self.residues[k]["atoms"][name] for k in keys], float)

    def has_atoms(self, k: Key, names: list[str]) -> bool:
        return all(n in self.residues[k]["atoms"] for n in names)

    @property
    def receptor_maegz(self) -> Path:
        return self.prep_dir / "export" / f"{self.target}_{self.pdb_id}_receptor.maegz"

    @property
    def prepared_maegz(self) -> Path:
        """The authoritative prepared complex (full bond table) of this run."""
        return self.prep_dir / f"{self.target}_{self.pdb_id}_prepared_{self.prep_dir.name}.maegz"

    @property
    def complex_atoms_path(self) -> Path:
        return self.prep_dir / "export" / "atoms_complex.json"


def load(data_dir: Path, target: str, label: str) -> Protein:
    prep = data_dir / "prepared" / target / label
    plan = json.loads((prep / "plan.json").read_text())
    atoms = [a for a in json.loads((prep / "export" / "atoms_receptor.json").read_text()) if a["role"] == "protein"]
    p = Protein(target, plan["pdb_id"], prep, plan, atoms)
    for a in atoms:
        k = (a["chain"], int(a["resnum"]), a["icode"] or "")
        r = p.residues.setdefault(k, {"resname": a["resname"], "atoms": {}})
        if r["resname"] != a["resname"]:
            raise ValueError(f"{target} {rid(k)}: two residue names {r['resname']}/{a['resname']}")
        r["atoms"][a["name"]] = (float(a["x"]), float(a["y"]), float(a["z"]))
    return p
