import pytest

from protease_pockets.prep import cif_facts
from protease_pockets.prep.plan import mature_chains


def test_mature_chains_leaves_clipped():
    chains = [{"description": "precursor", "start": 16, "end": 686},
              {"description": "A", "start": 16, "end": 444}, {"description": "B", "start": 445, "end": 686}]
    out = mature_chains(chains, 363, 686)
    assert [(c["description"], c["start"], c["end"]) for c in out] == [("A", 363, 444), ("B", 445, 686)]


def test_mature_chains_outside_construct_dropped():
    chains = [{"description": "L", "start": 328, "end": 363}, {"description": "H", "start": 364, "end": 622}]
    assert [c["description"] for c in mature_chains(chains, 364, 622)] == ["H"]


def test_cif_facts_from_thrombin_fixture(fixtures):
    block = cif_facts.read_block(fixtures / "thrombin_1ppb_site.cif")
    ref = cif_facts.choose_reference(cif_facts.unp_references(block))
    assert ref["accession"] == "P00734" and ref["ref_ids"] == ["1", "2"]   # one reference per entity, merged
    assert cif_facts.construct_range(ref) == (328, 622)
    assert cif_facts.target_chains(ref) == ["H", "L"]


def test_residue_map_handles_insertion_codes(fixtures):
    """Chymotrypsin numbering (60A, 60B, ...) maps per residue; a constant offset would be wrong."""
    path = fixtures / "thrombin_1ppb_site.cif"
    ref = cif_facts.choose_reference(cif_facts.unp_references(cif_facts.read_block(path)))
    with pytest.raises(ValueError, match="inconsistent"):   # the trimmed fixture's light-chain header is inconsistent
        cif_facts.residue_map(path, ref)
    ref["alignments"] = [a for a in ref["alignments"] if a["chain"] == "H"]
    rows = cif_facts.residue_map(path, ref)
    by = {(r["chain"], r["auth"], r["icode"]): r for r in rows}
    h = [r for r in rows if r["chain"] == "H"]
    assert any(r["icode"] for r in h)
    # UniProt = 363 + label_seq for the heavy chain (alignment starts at label 1 = UniProt 364) ...
    assert all(r["uniprot"] == 363 + r["label"] for r in h)
    # ... so the inserted residues get their own consecutive numbers, unlike author number + constant offset
    a60, b60 = by[("H", 60, "A")], by[("H", 60, "B")]
    assert b60["uniprot"] == a60["uniprot"] + 1
    assert len({(r["chain"], r["uniprot"]) for r in rows}) == len(rows)


def test_choose_reference_errors():
    refs = [{"ref_id": "1", "accession": "P1", "alignments": []}, {"ref_id": "2", "accession": "P2", "alignments": []}]
    with pytest.raises(ValueError):
        cif_facts.choose_reference(refs)
    with pytest.raises(ValueError):
        cif_facts.choose_reference(refs, "P3")
    assert cif_facts.choose_reference(refs, "P2")["accession"] == "P2"


def test_residue_ranges():
    assert cif_facts.residue_ranges([3, 1, 2, 7, 9, 10]) == "1-3, 7, 9-10"


def test_copy_families():
    from protease_pockets.prep.plan import copy_families

    def al(chain, b, e):
        return {"chain": chain, "db_beg": b, "db_end": e}

    # chymotrypsin 6CHA: two copies of three chains
    chy = {"alignments": [al("A", 1, 13), al("E", 1, 13), al("B", 16, 146), al("F", 16, 146), al("C", 149, 245), al("G", 149, 245)]}
    assert copy_families(chy) == [["A", "E"], ["B", "F"], ["C", "G"]]
    # FXIIa 6X0T: three copies of one chain
    assert copy_families({"alignments": [al("A", 357, 615), al("B", 357, 615), al("C", 357, 615)]}) == [["A", "B", "C"]]
    # thrombin: light and heavy chain are different segments, not copies
    assert copy_families({"alignments": [al("L", 328, 363), al("H", 364, 622)]}) == [["H"], ["L"]]


def test_multi_copy_needs_the_approved_chain(settings):
    from pathlib import Path

    from protease_pockets.prep.config import load_het_groups, load_prep_config
    from protease_pockets.prep.plan import build_plan

    class Resp:
        retrieved_at = "x"

        def json(self):
            raise AssertionError("must fail before UniProt is needed")

    class Client:
        def request(self, *a, **k):
            return Resp()

    cfg, _ = load_prep_config(settings)
    cif = Path(settings.project_root / "tests/fixtures/synthetic_altloc.cif")
    # a CIF without UniProt references fails early and clearly (no silent guess)
    with pytest.raises(ValueError):
        build_plan(settings, Client(), cfg, load_het_groups(settings), cif, "T")
