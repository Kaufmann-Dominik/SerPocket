"""mmCIF parsing helpers built on gemmi (standard Python environment only).

Residues are addressed by author numbering with insertion codes (``ResidueId``); the mmCIF
``label_seq_id`` is kept alongside for the mapping to entity sequences and UniProt.
"""

from __future__ import annotations

import gzip
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator

import gemmi
import numpy as np

from .residues import ResidueId

# Heavy atoms of standard amino acids (excluding OXT), used for side-chain completeness.
STANDARD_HEAVY_ATOMS = {
    "ALA": 5, "ARG": 11, "ASN": 8, "ASP": 8, "CYS": 6, "GLN": 9, "GLU": 9, "GLY": 4, "HIS": 10, "ILE": 8,
    "LEU": 8, "LYS": 9, "MET": 8, "PHE": 11, "PRO": 7, "SER": 6, "THR": 7, "TRP": 14, "TYR": 12, "VAL": 7,
}


@dataclass
class AtomRec:
    name: str
    element: str
    altloc: str
    occupancy: float
    b_iso: float
    xyz: np.ndarray


@dataclass
class ResidueRec:
    rid: ResidueId
    name: str
    label_seq: int | None
    label_asym: str
    entity_id: str
    het: bool
    atoms: list[AtomRec] = field(default_factory=list)

    def heavy_atoms(self, altloc_first_only: bool = True) -> list[AtomRec]:
        heavy = [a for a in self.atoms if a.element not in ("H", "D")]
        if not altloc_first_only:
            return heavy
        # Keep, for every atom name, the first altloc (blank or the first letter encountered).
        seen: dict[str, AtomRec] = {}
        for a in heavy:
            seen.setdefault(a.name, a)
        return list(seen.values())

    @property
    def altlocs(self) -> list[str]:
        return sorted({a.altloc for a in self.atoms if a.altloc})

    def atom(self, name: str) -> AtomRec | None:
        for a in self.atoms:
            if a.name == name:
                return a
        return None

    def coords(self) -> np.ndarray:
        heavy = self.heavy_atoms()
        return np.array([a.xyz for a in heavy]) if heavy else np.zeros((0, 3))

    @property
    def mean_occupancy(self) -> float:
        heavy = self.heavy_atoms()
        return float(np.mean([a.occupancy for a in heavy])) if heavy else 0.0


@dataclass
class Connection:
    conn_type: str
    a: ResidueId
    a_name: str
    a_atom: str
    b: ResidueId
    b_name: str
    b_atom: str
    distance: float | None


class StructureModel:
    """First model of an mmCIF entry, indexed by ResidueId."""

    def __init__(self, path: Path):
        self.path = Path(path)
        self.doc = gemmi.cif.read(str(path))
        self.st = gemmi.make_structure_from_block(self.doc[0])
        self.st.setup_entities()
        self.model = self.st[0]
        self.residues: dict[ResidueId, ResidueRec] = {}
        self.chain_order: dict[str, list[ResidueId]] = {}
        for ch in self.model:
            for res in ch:
                rid = ResidueId(ch.name, res.seqid.num, res.seqid.icode)
                rec = self.residues.get(rid)
                if rec is None:
                    rec = ResidueRec(rid, res.name, res.label_seq if res.label_seq is not None else None,
                                     res.subchain, res.entity_id, res.het_flag == "H")
                    self.residues[rid] = rec
                    self.chain_order.setdefault(ch.name, []).append(rid)
                for at in res:
                    rec.atoms.append(AtomRec(at.name, at.element.name.upper(), at.altloc if at.altloc != "\0" else "",
                                             at.occ, at.b_iso, np.array([at.pos.x, at.pos.y, at.pos.z])))
        self.entity_sequences = {e.name: list(e.full_sequence) for e in self.st.entities}

    # ------------------------------------------------------------------ residues
    def get(self, rid: ResidueId) -> ResidueRec | None:
        return self.residues.get(rid)

    def chain_residues(self, chain: str) -> list[ResidueRec]:
        return [self.residues[r] for r in self.chain_order.get(chain, [])]

    def label_to_auth(self, chain: str, entity_id: str | None = None) -> dict[int, ResidueId]:
        out = {}
        for rec in self.chain_residues(chain):
            if rec.label_seq is not None and (entity_id is None or rec.entity_id == entity_id):
                out.setdefault(rec.label_seq, rec.rid)
        return out

    def polymer_chains(self, entity_id: str) -> list[str]:
        return sorted({rec.rid.chain for rec in self.residues.values() if rec.entity_id == entity_id and not rec.het})

    def residues_of(self, chain: str, entity_id: str) -> list[ResidueRec]:
        return [r for r in self.chain_residues(chain) if r.entity_id == entity_id]

    def unobserved_label_seq(self, chain: str, entity_id: str) -> list[int]:
        seq_len = len(self.entity_sequences.get(entity_id, []))
        observed = {r.label_seq for r in self.residues_of(chain, entity_id) if r.label_seq is not None}
        return [i for i in range(1, seq_len + 1) if i not in observed]

    def nonpolymer_residues(self) -> list[ResidueRec]:
        out = []
        for rec in self.residues.values():
            ent = self._entity(rec.entity_id)
            if ent is not None and ent.entity_type in (gemmi.EntityType.NonPolymer, gemmi.EntityType.Branched):
                out.append(rec)
        return out

    def _entity(self, entity_id: str):
        for e in self.st.entities:
            if e.name == entity_id:
                return e
        return None

    def entity_type(self, entity_id: str) -> str:
        e = self._entity(entity_id)
        return e.entity_type.name if e is not None else "Unknown"

    # ------------------------------------------------------------------ geometry
    def coords_of(self, rids: Iterable[ResidueId]) -> np.ndarray:
        arrs = [self.residues[r].coords() for r in rids if r in self.residues]
        arrs = [a for a in arrs if len(a)]
        return np.vstack(arrs) if arrs else np.zeros((0, 3))

    def residues_within(self, coords: np.ndarray, radius: float, polymer_only: bool = True,
                        exclude: set[ResidueId] | None = None) -> dict[ResidueId, float]:
        """Residues with any heavy atom within ``radius`` of any point in ``coords`` (min distance)."""
        out: dict[ResidueId, float] = {}
        if len(coords) == 0:
            return out
        exclude = exclude or set()
        for rid, rec in self.residues.items():
            if rid in exclude or (polymer_only and (rec.het or rec.label_seq is None)) or rec.name == "HOH":
                continue
            rc = rec.coords()
            if not len(rc):
                continue
            d = min_distance(rc, coords)
            if d <= radius:
                out[rid] = d
        return out

    # ------------------------------------------------------------------ connections
    def connections(self) -> list[Connection]:
        out = []
        for c in self.st.connections:
            p1, p2 = c.partner1, c.partner2
            a = ResidueId(p1.chain_name, p1.res_id.seqid.num, p1.res_id.seqid.icode)
            b = ResidueId(p2.chain_name, p2.res_id.seqid.num, p2.res_id.seqid.icode)
            out.append(Connection(c.type.name, a, p1.res_id.name, p1.atom_name, b, p2.res_id.name, p2.atom_name,
                                  c.reported_distance if c.reported_distance > 0 else None))
        return out


def min_distance(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) == 0 or len(b) == 0:
        return float("inf")
    d = np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1))
    return float(d.min())


def atom_distance(r1: ResidueRec | None, n1: str, r2: ResidueRec | None, names2: Iterable[str]) -> float | None:
    if r1 is None or r2 is None:
        return None
    a = r1.atom(n1)
    if a is None:
        return None
    ds = [float(np.linalg.norm(a.xyz - b.xyz)) for n in names2 if (b := r2.atom(n)) is not None]
    return min(ds) if ds else None


def side_chain_complete(rec: ResidueRec) -> bool | None:
    expected = STANDARD_HEAVY_ATOMS.get(rec.name)
    if expected is None:
        return None
    names = {a.name for a in rec.heavy_atoms() if a.name != "OXT"}
    return len(names) >= expected


# --------------------------------------------------------------------------- validation XML


@dataclass
class ValidationResidue:
    rid: ResidueId
    resname: str
    altcode: str
    rsrz: float | None
    rscc: float | None
    rsr: float | None
    avgoccu: float | None
    q_score: float | None


def _f(v: str | None) -> float | None:
    try:
        return float(v) if v not in (None, "", "?", ".") else None
    except ValueError:
        return None


def parse_validation_xml(path: Path) -> tuple[dict, dict[ResidueId, list[ValidationResidue]]]:
    """wwPDB validation report → (entry-level attributes, per-residue records)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    entry: dict = {}
    residues: dict[ResidueId, list[ValidationResidue]] = {}
    with opener(path, "rb") as fh:
        for _, el in ET.iterparse(fh, events=("end",)):
            if el.tag == "Entry":
                entry = dict(el.attrib)
            elif el.tag == "ModelledSubgroup":
                if el.get("model", "1") != "1":
                    el.clear()
                    continue
                rid = ResidueId(el.get("chain", ""), int(el.get("resnum", "0")), (el.get("icode") or "").strip())
                residues.setdefault(rid, []).append(ValidationResidue(
                    rid, el.get("resname", ""), (el.get("altcode") or "").strip(), _f(el.get("rsrz")),
                    _f(el.get("rscc")), _f(el.get("rsr")), _f(el.get("avgoccu")), _f(el.get("Q_score"))))
                el.clear()
    return entry, residues


def iter_heavy(recs: Iterable[ResidueRec]) -> Iterator[AtomRec]:
    for r in recs:
        yield from r.heavy_atoms()
