import pytest

from protease_pockets.structure_selection import anchor_score, drugbank_groups, prescreen, sp_overlap, tier_b_ids


def test_anchor_score():
    a = [(1.2, 1.0), (2.0, 0.75), (2.5, 0.5), (3.0, 0.0)]
    assert anchor_score(1.0, a) == 1.0 and anchor_score(3.5, a) == 0.0
    assert anchor_score(2.25, a) == pytest.approx(0.625)
    assert anchor_score(None, a) is None


def test_sp_overlap():
    poly = {"uniprot_alignments": [{"accession": "P1", "regions": [(1, 100, 50)]}]}
    assert sp_overlap(poly, "P1", (100, 199)) == 0.5
    assert sp_overlap(poly, "P2", (100, 199)) == 0.0


def test_drugbank_groups_list_or_string():
    assert drugbank_groups({"drugbank_groups": ["approved", "investigational"]}) == {"approved", "investigational"}
    assert drugbank_groups({"drugbank_groups": "approved; withdrawn"}) == {"approved", "withdrawn"}
    assert drugbank_groups({}) == set()


def _entry(pdb, res, ligs=(), partners=(), method="X-ray", cover=True):
    polys = [{"is_target": True, "uniprot": ["P1"], "polymer_type": "Protein",
              "uniprot_alignments": [{"accession": "P1", "regions": [(1, 100, 100 if cover else 10)]}]}]
    polys += [{"is_target": False, "uniprot": [], "polymer_type": "Protein"} for _ in partners]
    return {"pdb_id": pdb, "resolution": res, "method": method, "methods": [], "rfree": 0.2, "binding_affinity": [],
            "nonpolymers": [{"comp_id": c, "heavy_atoms": h, "inchikey": f"K{c}", "drugbank_groups": None}
                            for c, h in ligs], "polymers": polys}


def test_prescreen_reasons(settings):
    rt = {"entities": [{"accession": "P1", "sp_domain": [100, 199]}]}
    entries = [_entry("1AAA", 1.5, [("LIG", 30)]), _entry("1BBB", 3.4, [("LIG", 30)]),
               _entry("1CCC", 1.5, [("SO4", 5), ("GOL", 6)]), _entry("1DDD", 1.5, [("LIG", 30)], cover=False),
               _entry("1EEE", 1.6, partners=[1])]
    pre = {p["pdb_id"]: p for p in prescreen(entries, rt, settings.selection, {})}
    assert pre["1AAA"]["passes"] and pre["1AAA"]["binder_kind"] == "small_molecule"
    assert "resolution" in pre["1BBB"]["reasons"][0]
    assert "no candidate ligand" in pre["1CCC"]["reasons"][0]
    assert "coverage" in pre["1DDD"]["reasons"][0]
    assert pre["1EEE"]["binder_kind"] == "polypeptide"


def test_tier_b_buckets_and_always_include():
    pre = [{"pdb_id": f"S{i}", "passes": True, "accession": "P1", "prescore": 1 - i / 10, "always_include": False,
            "binder_kind": "small_molecule"} for i in range(5)]
    pre += [{"pdb_id": f"P{i}", "passes": True, "accession": "P1", "prescore": 2.0, "always_include": False,
             "binder_kind": "polypeptide"} for i in range(5)]
    pre += [{"pdb_id": "DRUG", "passes": True, "accession": "P1", "prescore": 0.0, "always_include": True,
             "binder_kind": "small_molecule"},
            {"pdb_id": "BAD", "passes": False, "accession": "P1", "prescore": 9, "always_include": True,
             "binder_kind": "small_molecule"}]
    ids = tier_b_ids(pre, 2, 1)
    assert ids == sorted(["S0", "S1", "P0", "DRUG"])
