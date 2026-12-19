import pytest

from protease_pockets.mmcif_utils import StructureModel
from protease_pockets.residues import ResidueId
from protease_pockets.structure_validation import assess_activation, assess_triad, find_mutations


@pytest.fixture(scope="module")
def model(fixtures):
    return StructureModel(fixtures / "thrombin_1ppb_site.cif")


def _resolved(**kw):
    base = {"triad_candidates": {"H": [57], "D": [102], "S": [195]}, "mature_start": 16, "asp194": 194}
    base.update(kw)
    return base


def _identity_map(model):
    """Chymotrypsin numbering used as a stand-in for UniProt numbering (no insertion codes)."""
    return {r.rid.seqnum: r.rid for r in model.chain_residues("H") if not r.rid.icode and not r.het}


def test_triad_complete_and_geometric(model):
    t = assess_triad(model, _identity_map(model), _resolved(), 4.0, 3.6)
    assert t["complete"] and t["geometry_ok"]
    assert t["his"]["residue"] == "H:57" and t["ser"]["residue"] == "H:195"
    assert t["his_ne2_ser_og"] < 4.0


def test_triad_ambiguous_asp_resolved_geometrically(model):
    t = assess_triad(model, _identity_map(model), _resolved(triad_candidates={"H": [57], "D": [189, 102], "S": [195]}),
                     4.0, 3.6)
    assert t["asp"]["uniprot_pos"] == 102
    assert any("geometrically" in n for n in t["notes"])


def test_triad_mutation_detected(model):
    m = _identity_map(model)
    m[195] = ResidueId("H", 196)  # pretend the catalytic Ser position holds Gly196
    t = assess_triad(model, m, _resolved(), 4.0, 3.6)
    assert not t["complete"] and t["mutated"][0]["observed"] == "GLY"


def test_active_by_salt_bridge(model):
    act = assess_activation(model, _identity_map(model), {1: 16, 2: 17}, _resolved(), True, 4.0, 2.0)
    assert act["state"] == "active" and act["salt_bridge_distance"] < 4.0


def test_zymogen_when_precursor_in_construct_without_salt_bridge(model):
    m = _identity_map(model)
    m[194] = ResidueId("H", 102)  # break the salt bridge on purpose (Asp102 is far from Ile16 N)
    act = assess_activation(model, m, {1: 15, 2: 16}, _resolved(), True, 4.0, 2.0)
    assert act["state"] == "zymogen" and act["precursor_in_construct"]


def test_uncertain_when_free_terminus_but_no_salt_bridge(model):
    m = _identity_map(model)
    m[194] = ResidueId("H", 102)
    act = assess_activation(model, m, {1: 16}, _resolved(), True, 4.0, 2.0)
    assert act["state"] == "uncertain"


def test_factor_b_mode_without_salt_bridge(model):
    act = assess_activation(model, _identity_map(model), {1: 16}, _resolved(), False, 4.0, 2.0)
    assert act["state"] == "active"
    act = assess_activation(model, _identity_map(model), {1: 15, 2: 16}, _resolved(), False, 4.0, 2.0)
    assert act["state"] == "zymogen"


def test_find_mutations():
    muts = find_mutations("ACDA", {1: 10, 2: 11, 3: 12, 4: 13}, "X" * 9 + "ACEA",
                          {3: ResidueId("A", 12)})
    assert muts == [{"uniprot_pos": 12, "wild_type": "E", "observed": "D", "label_seq": 3, "residue": "A:12"}]
