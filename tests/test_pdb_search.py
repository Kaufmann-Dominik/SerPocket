import json

import pytest

from protease_pockets.pdb_search import (ImmutableFileError, build_search_query, parse_search_result,
                                         store_immutable, summarise_entry, update_manifest, verify_raw)


def test_search_query_uses_uniprot_accession_not_text():
    q = build_search_query("O00187", ["X-RAY DIFFRACTION", "ELECTRON MICROSCOPY"])
    params = [n["parameters"] for n in q["query"]["nodes"]]
    assert {"attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
            "operator": "exact_match", "value": "O00187"} in params
    assert any(p["attribute"] == "exptl.method" and "ELECTRON MICROSCOPY" in p["value"] for p in params)
    assert q["request_options"]["return_all_hits"] is True


def test_parse_search_result(fixtures):
    ids = parse_search_result(json.loads((fixtures / "rcsb_search_O00187.json").read_text()))
    assert ids == sorted(ids) and {"9D40", "3TVJ", "1ZJK"} <= set(ids)
    assert parse_search_result(None) == []


@pytest.fixture
def entries(fixtures):
    data = json.loads((fixtures / "rcsb_graphql_masp2_subset.json").read_text())
    return {e["rcsb_id"]: summarise_entry(e, ["O00187"]) for e in data["data"]["entries"]}


def test_summarise_9d40(entries):
    e = entries["9D40"]
    assert e["method"] == "X-ray" and e["resolution"] == pytest.approx(1.76)
    assert e["citation"]["doi"] == "10.1016/j.ejmech.2025.117238"
    target = [p for p in e["polymers"] if p["is_target"]]
    assert len(target) == 1 and target[0]["uniprot"] == ["O00187"]
    assert target[0]["uniprot_alignments"][0]["regions"] == [(1, 363, 324)]
    comps = {n["comp_id"]: n for n in e["nonpolymers"]}
    assert "A1A1Z" in comps and "GOL" in comps
    lig = comps["A1A1Z"]
    assert lig["inchikey"] and lig["heavy_atoms"] > 20
    assert lig["instances"][0]["val_RSCC"] is not None


def test_summarise_peptide_partner(entries):
    e = entries["3TVJ"]
    partners = [p for p in e["polymers"] if not p["is_target"]]
    assert partners and all(p["length"] < 100 for p in partners)


def test_store_immutable(tmp_path):
    p = tmp_path / "X" / "1ABC.cif"
    f = store_immutable(p, b"data", "https://x/1ABC.cif", "2026-01-01T00:00:00+00:00", "1.0")
    assert verify_raw(p) and f.sha256 and not (p.stat().st_mode & 0o222)
    store_immutable(p, b"data", "https://x/1ABC.cif", "later", "1.0")  # identical content: fine
    with pytest.raises(ImmutableFileError):
        store_immutable(p, b"changed", "https://x/1ABC.cif", "later", "2.0")
    update_manifest(tmp_path / "MANIFEST.tsv", tmp_path, [f])
    lines = (tmp_path / "MANIFEST.tsv").read_text().splitlines()
    assert lines[0].startswith("path\tsha256") and lines[1].startswith("X/1ABC.cif\t")
