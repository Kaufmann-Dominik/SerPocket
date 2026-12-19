"""PDB ↔ UniProt residue mapping (Phase 1; extended in Phase 5 for cross-protease correspondence).

Two independent sources are combined:

1. SIFTS-derived segment alignments as served by the RCSB Data API (``rcsb_polymer_entity_align``),
   mapping entity ``label_seq_id`` → UniProt position.
2. A local pairwise alignment of the entity sequence against the UniProt sequence (Biopython),
   used as a cross-check and as a fallback.

Structure residues are then addressed by author numbering with insertion codes (``ResidueId``),
via the ``label_seq_id`` ↔ ``auth_seq_id``/``pdbx_PDB_ins_code`` pairs of the mmCIF file.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

from Bio import Align
from Bio.Align import substitution_matrices

from .residues import ResidueId


def regions_to_map(regions: Iterable[tuple[int, int, int]]) -> dict[int, int]:
    """SIFTS aligned regions (entity_beg, ref_beg, length) → {label_seq_id: uniprot_pos}."""
    out: dict[int, int] = {}
    for ent_beg, ref_beg, length in regions:
        for k in range(length):
            out[ent_beg + k] = ref_beg + k
    return out


def _aligner(mode: str = "local") -> Align.PairwiseAligner:
    al = Align.PairwiseAligner()
    al.mode = mode
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -10
    al.extend_gap_score = -0.5
    return al


@dataclass
class AlignmentResult:
    mapping: dict[int, int]  # 1-based position in seq_a -> 1-based position in seq_b
    identity: float  # identical / aligned pairs
    n_aligned: int
    n_identical: int
    coverage_b: float  # aligned pairs / len(seq_b)


def align_sequences(seq_a: str, seq_b: str, mode: str = "local") -> AlignmentResult:
    """Pairwise alignment; returns the residue mapping a→b (1-based) and identity statistics."""
    seq_a = seq_a.replace("\n", "").upper()
    seq_b = seq_b.replace("\n", "").upper()
    if not seq_a or not seq_b:
        return AlignmentResult({}, 0.0, 0, 0, 0.0)
    aln = _aligner(mode).align(seq_a, seq_b)[0]
    mapping: dict[int, int] = {}
    ident = 0
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        for i, j in zip(range(a0, a1), range(b0, b1)):
            mapping[i + 1] = j + 1
            ident += seq_a[i] == seq_b[j]
    n = len(mapping)
    return AlignmentResult(mapping, ident / n if n else 0.0, n, ident, n / len(seq_b))


def domain_identity(entity_seq: str, domain_seq: str) -> AlignmentResult:
    """Identity of an entity to a UniProt domain (local alignment; coverage relative to the domain)."""
    return align_sequences(entity_seq, domain_seq, mode="local")


def cross_check(sifts: dict[int, int], aligned: dict[int, int]) -> float | None:
    """Fraction of SIFTS-mapped positions that the independent alignment maps identically."""
    common = [k for k in sifts if k in aligned]
    if not common:
        return None
    return sum(sifts[k] == aligned[k] for k in common) / len(common)


def best_mapping(entity_seq: str, uniprot_seq: str, sifts_regions: list[tuple[int, int, int]] | None,
                 min_agreement: float = 0.95) -> tuple[dict[int, int], dict]:
    """label_seq_id → UniProt map with provenance.

    SIFTS is preferred when it agrees with the independent alignment; otherwise the alignment is used
    and the disagreement is reported.
    """
    aln = align_sequences(entity_seq, uniprot_seq, mode="local")
    info = {"alignment_identity": round(aln.identity, 4), "alignment_n": aln.n_aligned}
    if sifts_regions:
        sifts = regions_to_map(sifts_regions)
        agreement = cross_check(sifts, aln.mapping)
        info["sifts_agreement"] = None if agreement is None else round(agreement, 4)
        if agreement is not None and agreement >= min_agreement:
            info["source"] = "SIFTS (cross-checked)"
            return sifts, info
        info["source"] = "pairwise alignment (SIFTS disagreed)"
        return aln.mapping, info
    info["source"] = "pairwise alignment (no SIFTS)"
    return aln.mapping, info


def compose(label_to_uniprot: dict[int, int], label_to_auth: dict[int, ResidueId]) -> dict[int, ResidueId]:
    """UniProt position → structure residue (author numbering)."""
    out: dict[int, ResidueId] = {}
    for label, unp in label_to_uniprot.items():
        res = label_to_auth.get(label)
        if res is not None:
            out[unp] = res
    return out
