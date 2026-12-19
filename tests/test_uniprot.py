import json

from protease_pockets.uniprot import parse_entry, parse_fasta


def _entry(fixtures):
    return json.loads((fixtures / "uniprot_P48740_trimmed.json").read_text())


def test_masp1_domain_and_mature_chain(fixtures):
    e = parse_entry(_entry(fixtures), "P48740-1")
    assert e.organism == "Homo sapiens"
    assert e.sp_domain == (449, 696)
    assert e.mature_start == 449 and e.mature_start_residue == "I"  # Ile16 equivalent


def test_masp1_triad_ambiguity_is_reported_not_guessed(fixtures):
    e = parse_entry(_entry(fixtures), "P48740-1")
    assert e.triad["H"] == 490 and e.triad["S"] == 646
    assert e.triad["D"] is None and sorted(e.triad_candidates["D"]) == [497, 552]
    assert e.triad_ambiguous
    assert any("ignored" in n for n in e.notes)  # non-H/D/S isoform positions
    assert e.asp194 == 645 and e.sequence[644] == "D"


def test_isoforms_listed(fixtures):
    e = parse_entry(_entry(fixtures), "P48740-1")
    assert e.isoforms["P48740-2"] == "MASP-3"


def test_mature_chain_prefers_latest_containing_chain():
    data = {"primaryAccession": "X", "sequence": {"value": "A" * 40 + "IVGG" + "A" * 60},
            "organism": {"scientificName": "Homo sapiens", "taxonId": 9606},
            "features": [
                {"type": "Chain", "description": "precursor", "location": {"start": {"value": 1}, "end": {"value": 104}}},
                {"type": "Chain", "description": "heavy", "location": {"start": {"value": 41}, "end": {"value": 104}}},
                {"type": "Domain", "description": "Peptidase S1", "location": {"start": {"value": 41}, "end": {"value": 104}}},
            ]}
    e = parse_entry(data, "X-1")
    assert e.mature_start == 41 and e.mature_start_residue == "I"


def test_parse_fasta():
    assert parse_fasta(">sp|X|Y\nACD\nEFG\n") == "ACDEFG"
