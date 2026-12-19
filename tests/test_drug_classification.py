import pytest

from protease_pockets.drug_classification import classify

MOL4 = {"molecule_chembl_id": "CHEMBL1", "pref_name": "RIVAROXABAN", "max_phase": "4.0", "first_approval": 2008}
FDA = [{"application_number": "NDA022406", "sponsor": "JANSSEN", "brands": ["XARELTO"]}]


def test_approved_requires_regulatory_record():
    ds = classify("K", "RIV", MOL4, "exact", FDA, [], [], True)
    assert ds.status == "approved"
    assert any(e["source"] == "FDA Drugs@FDA" and "022406" in e["url"] for e in ds.evidence)


def test_phase4_without_regulatory_record_is_not_approved():
    ds = classify("K", "RIV", MOL4, "exact", [], [], [], True)
    assert ds.status == "clinical" and any("not classified as approved" in f for f in ds.flags)


def test_curated_ema_evidence_counts_only_when_verified():
    cur = [{"status": "approved", "source": "EMA EPAR", "url": "https://www.ema.europa.eu/x",
            "verification_status": "verified"}]
    assert classify("K", "X", MOL4, "exact", [], [], cur, True).status == "approved"
    cur[0]["verification_status"] = "needs_human_verification"
    assert classify("K", "X", MOL4, "exact", [], [], cur, True).status == "clinical"


def test_curated_approved_without_regulator_is_ignored():
    cur = [{"status": "approved", "source": "publication", "verification_status": "verified"}]
    ds = classify("K", "X", None, None, [], [], cur, True)
    assert ds.status != "approved" and any("ignored" in f for f in ds.flags)


@pytest.mark.parametrize("phase,expected", [("3.0", "clinical"), ("0.5", "clinical"), (None, "experimental")])
def test_phase_mapping(phase, expected):
    mol = {"molecule_chembl_id": "C", "pref_name": "X", "max_phase": phase}
    assert classify("K", "X", mol, "exact", [], [], [], True).status == expected


def test_other_without_any_evidence():
    assert classify(None, "X", None, None, [], [], [], False).status == "other"


def test_connectivity_match_flagged():
    ds = classify("K", "MIT", MOL4, "connectivity", FDA, [], [], True)
    assert ds.status == "approved" and any("connectivity" in f for f in ds.flags)


def test_approved_drug_for_unrelated_target_gets_no_credit():
    """An approved antibiotic crystallised in a protease structure must not earn drug credit."""
    mol = {"molecule_chembl_id": "C", "pref_name": "SULFAMETHOXAZOLE", "max_phase": "4.0"}
    ds = classify("K", "08D", mol, "exact", [{"application_number": "NDA1", "sponsor": "x", "brands": []}], [], [],
                  has_activity_evidence=False)
    assert ds.status == "approved" and ds.relevant_to_target is False
    assert any("unrelated target" in f for f in ds.flags)


def test_relevance_from_mechanism_or_activity():
    mol = {"molecule_chembl_id": "C", "pref_name": "X", "max_phase": "4.0"}
    mech = [{"mechanism_of_action": "Coagulation factor X inhibitor", "target_chembl_id": "T1"}]
    assert classify("K", "X", mol, "exact", [], [], [], False, mechanism_on_target=mech).relevant_to_target
    assert classify("K", "X", mol, "exact", [], [], [], True).relevant_to_target
