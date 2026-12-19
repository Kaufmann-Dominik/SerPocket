"""Spec 3.3 QC evaluation: flags, expected deviations (D16) and the report-only rule (D33)."""

import copy

import pytest

from protease_pockets.prep import qc, summary
from protease_pockets.prep.config import load_prep_config

PLAN = {"accession": "P00766", "manifest_accession": "P00766"}
GOOD = {
    "chains": [{"chain": "B", "n_residues": 131, "n_compared": 131, "identity": 1.0, "n_outside_uniprot_sequence": 0, "range": [16, 146]}],
    "domain": {"domain": [16, 243], "n_expected": 228, "n_present": 226, "missing": [1, 2]},
    "triad": {"H": {"position": 57, "present": True, "type_ok": True}, "D": {"position": 102, "present": True, "type_ok": True},
              "S": {"position": 195, "present": True, "type_ok": True}},
    "gaps": [], "valence": {"n_checked": 100, "n_invalid": 0, "examples": []}, "site_protonation": [],
    "clashes": {"count": 3, "worst": [], "in_site": {"count": 2, "worst": [], "heavy": {"count": 0, "worst": []}}},
    "covalent": {"peptide": 10, "disulfide": 1, "ligand_protein": [], "unexpected": []},
    "ligand_geometry": {"n_bonds": 5, "n_angles": 6, "max_bond_delta": 0.02, "max_angle_delta": 2.0},
    "site_waters": {"radius": 5.0, "original": 10, "retained": 10, "lost": [], "prepared": 10, "new_in_prepared": 0},
}
OUTCHECK = {"triad": {"geometry": {"His NE2 - Ser OG (A)": 2.8}}}


@pytest.fixture()
def cfg(settings):
    return load_prep_config(settings, "MASP2")[0]


def run(m, cfg, outcheck=OUTCHECK, target="MASP2", export=None):
    return {i.topic: i for i in qc.evaluate(m, outcheck, export or {}, PLAN, cfg, target)}


def test_clean_structure_has_nothing_to_review(cfg):
    items = run(GOOD, cfg)
    assert all(i.status in ("ok", "info") for i in items.values()), {k: v.status for k, v in items.items()}


def test_contacts_with_hydrogens_are_reported_but_do_not_flag(cfg):
    items = run(GOOD, cfg)                      # GOOD has 2 H contacts in the site, none between heavy atoms
    assert items["Steric clashes"].status == "ok" and "2 contacts involving hydrogens" in items["Steric clashes"].summary


def test_site_clash_is_flagged_for_review_not_failed(cfg):
    m = copy.deepcopy(GOOD)
    m["clashes"]["in_site"]["heavy"] = {"count": 2, "worst": [{"atoms": "A:C - B:C", "distance": 2.8}]}
    items = run(m, cfg)
    assert items["Steric clashes"].status == "manual_review" and "2.8" in items["Steric clashes"].summary
    assert qc.to_dict(list(items.values()))["manual_review"] == ["Steric clashes"]


def test_self_inhibited_triad_is_expected_only_for_the_negative_control(cfg):
    far = {"triad": {"geometry": {"His NE2 - Ser OG (A)": 7.56}}}
    assert "CFD" in cfg.qc.negative_control_targets
    assert run(GOOD, cfg, far, "CFD")["Triad geometry"].status == "expected"
    assert run(GOOD, cfg, far, "MASP2")["Triad geometry"].status == "manual_review"


def test_unresolved_gap_near_site_needs_review_but_a_built_one_is_a_note(cfg):
    m = copy.deepcopy(GOOD)
    m["gaps"] = [{"chain": "A", "first": 70, "last": 72, "n": 3, "built_by_prime": 3, "still_missing": 0,
                  "flank_to_ligand": 6.0, "near_site": True}]
    assert run(m, cfg)["Missing residues near the site"].status == "info"
    m["gaps"][0].update(built_by_prime=0, still_missing=3)
    assert run(m, cfg)["Missing residues near the site"].status == "manual_review"


def test_unexpected_covalent_bond_wrong_residue_type_and_low_identity(cfg):
    m = copy.deepcopy(GOOD)
    m["covalent"]["unexpected"] = ["LIG1:C - SER195:OG: ligand-protein bond not present in the source"]
    m["triad"]["S"]["type_ok"] = False
    m["chains"][0]["identity"] = 0.8
    items = run(m, cfg)
    assert {items[t].status for t in ("Covalent bonds", "Catalytic triad", "Chain assignment")} == {"manual_review"}


def test_accession_mismatch_and_lost_waters(cfg):
    m = copy.deepcopy(GOOD)
    m["site_waters"].update(retained=5, lost=["HOH1", "HOH2", "HOH3", "HOH4", "HOH5"])
    items = {i.topic: i for i in qc.evaluate(m, OUTCHECK, {}, {"accession": "P1", "manifest_accession": "P2"}, cfg, "X")}
    assert items["Protein identity"].status == "manual_review"
    assert items["Binding-site waters"].status == "manual_review"


def test_export_round_trip_failure_and_unmapped_atoms_are_flagged(cfg):
    bad = {"coordinate_exports": {"complex": {"pdb": {"faithful_coordinates": False, "reasons": ["atom count 3 -> 2"]}}},
           "atom_map": {"rows": 10, "unmapped_heavy": 2, "unmapped_heavy_atoms": ["HOH5A:O"]}, "deviations": ["cut bond"]}
    items = qc.evaluate(GOOD, OUTCHECK, bad, PLAN, cfg, "MASP2")
    by = {i.topic: i for i in items}
    assert by["Coordinate exports (PDB, mmCIF)"].status == "manual_review"
    assert by["Atom mapping to the source mmCIF"].status == "manual_review"
    assert any(i.topic == "Deviation from the reference protocol" for i in items)


def test_qc_limits_are_in_the_config_and_report_only(settings):
    q = load_prep_config(settings)[0].qc
    assert q.site_clash_max == 0 and q.negative_control_targets == ["CFD"]


def test_summary_lists_overrides_and_non_trivial_cleaning_lines():
    run_ = {"overrides_applied": {"remove_chains": ["A"]}, "plan_notes": ["a note"], "export": {"deviations": ["cut bond"]}}
    clean = {"log": ["Chains removed by override (justification in the target config): A",
                     "Engineered mutations / differences vs. UniProt: 0",
                     "UniProt numbering: 228 residues mapped per residue, 0 renumbered (0 with insertion codes), 0 outside the alignment kept as is",
                     "Ligand: PBA1C (source: selection manifest)"]}
    dev = summary._deviations(run_, clean)
    assert "override remove_chains: ['A']" in dev and "plan note: a note" in dev and "cut bond" in dev
    assert any("Chains removed by override" in d for d in dev)
    assert not any("Engineered" in d or "UniProt numbering" in d or d.startswith("Ligand") for d in dev)
