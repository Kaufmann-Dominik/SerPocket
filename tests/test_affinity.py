import pytest

from protease_pockets.affinity_search import (best_affinity_class, confidence_for, from_bindingdb, from_chembl,
                                              from_curation, from_rcsb, identity_match, normalise_type, to_nM)

RIVA = "KGFYHTZWPPHNLQ-AWEZNQCLSA-N"
RIVA_STEREO = "KGFYHTZWPPHNLQ-CQSZACIVSA-N"  # same connectivity block, different stereo layer


@pytest.mark.parametrize("value,unit,mtype,expected", [
    (5, "nM", "Ki", 5.0), (5, "pM", "Ki", 0.005), (2.5, "uM", "IC50", 2500.0), (2.5, "µM", "Kd", 2500.0),
    (1, "mM", "Ki", 1e6), (1e-9, "M", "Ki", 1.0), (9.0, None, "pKi", 1.0),
])
def test_unit_normalisation(value, unit, mtype, expected):
    assert to_nM(value, unit, mtype) == pytest.approx(expected)


def test_no_nM_for_kinetic_parameters_or_unknown_units():
    assert to_nM(1000, "M-1 s-1", "kinact/Ki") is None
    assert to_nM(5, "furlongs", "Ki") is None


def test_type_normalisation():
    assert normalise_type("IC50") == "IC50" and normalise_type("ki") == "Ki"
    assert normalise_type("kinact/Ki") == "kinact/Ki" and normalise_type("k_inact/K_i") == "kinact/Ki"
    assert normalise_type("EC50") is None


def test_identity_match():
    assert identity_match(RIVA, RIVA) == "exact"
    assert identity_match(RIVA_STEREO, RIVA) == "connectivity"
    assert identity_match("QNZCBYKSOIHPEH-UHFFFAOYSA-N", RIVA) == "analogue"


def test_confidence_rules():
    assert confidence_for("exact", True, []) == "direct"
    assert confidence_for("exact", False, ["species mismatch"]) == "qualified"
    assert confidence_for("connectivity", True, ["variant"]) == "qualified"
    assert confidence_for("analogue", True, []) == "uncertain"


def test_rcsb_ic50_not_converted_and_low_identity_qualified():
    entry = {"pdb_id": "1ABC", "binding_affinity": [
        {"comp_id": "LIG", "type": "IC50", "value": 30, "unit": "nM", "symbol": "=", "provenance_code": "PDBbind",
         "reference_sequence_identity": 100},
        {"comp_id": "LIG", "type": "Ki", "value": 3, "unit": "nM", "provenance_code": "BindingDB",
         "reference_sequence_identity": 80},
        {"comp_id": "OTHER", "type": "Ki", "value": 1, "unit": "nM"}]}
    recs = from_rcsb(entry, "LIG", RIVA, "P00742")
    assert len(recs) == 2
    ic50 = next(r for r in recs if r.measurement == "IC50")
    assert ic50.value_nM == 30 and ic50.confidence == "direct" and any("not converted" in n for n in ic50.notes)
    ki = next(r for r in recs if r.measurement == "Ki")
    assert ki.confidence == "qualified"


def test_chembl_species_mismatch_and_analogues():
    acts = [
        {"activity_id": 1, "molecule_chembl_id": "M1", "target_chembl_id": "T1", "standard_type": "Ki",
         "standard_value": "0.4", "standard_units": "nM", "standard_relation": "=", "target_organism": "Homo sapiens",
         "document_chembl_id": "D1"},
        {"activity_id": 2, "molecule_chembl_id": "M1", "target_chembl_id": "T1", "standard_type": "Ki",
         "standard_value": "4", "standard_units": "nM", "target_organism": "Rattus norvegicus"},
        {"activity_id": 3, "molecule_chembl_id": "M2", "target_chembl_id": "T1", "standard_type": "Ki",
         "standard_value": "1", "standard_units": "nM", "target_organism": "Homo sapiens"},
    ]
    recs = from_chembl(acts, {"D1": {"doi": "10.1/x", "pubmed_id": 123}}, RIVA,
                       {"M1": RIVA, "M2": "QNZCBYKSOIHPEH-UHFFFAOYSA-N"}, "P00742", {"T1": "FXa"}, "Homo sapiens")
    assert len(recs) == 2  # analogue M2 never transferred
    human = next(r for r in recs if r.species == "Homo sapiens")
    assert human.confidence == "direct" and human.reference_doi == "10.1/x" and human.value_nM == pytest.approx(0.4)
    rat = next(r for r in recs if r.species != "Homo sapiens")
    assert rat.confidence == "qualified" and "species mismatch" in rat.notes[0]


def test_bindingdb_keeps_only_exact_or_variant():
    from rdkit import Chem
    smi = "Cc1ccccc1"
    key = Chem.MolToInchiKey(Chem.MolFromSmiles(smi))
    data = {"getLindsByPDBsResponse": {"affinities": [
        {"smile": smi, "affinity_type": "Ki", "affinity": ">10000", "pmid": "1", "doi": "10.1/y", "monomerid": "5"},
        {"smile": "c1ccccc1", "affinity_type": "Ki", "affinity": "3", "monomerid": "6"}]}}
    recs, n_an = from_bindingdb(data, key, "P1", None, "1ABC")
    assert n_an == 1 and len(recs) == 1
    assert recs[0].relation == ">" and recs[0].value == 10000


def test_curated_requires_matching_target_and_ligand():
    cur = [{"target_accession": "O00187", "comp_id": "A1A1Z", "measurement": "IC50", "value": 0.5, "unit": "uM",
            "doi": "10.1/z", "confidence": "direct", "verification_status": "needs_human_verification"}]
    assert from_curation(cur, None, "A1A1Z", "P48740") == []
    (r,) = from_curation(cur, None, "A1A1Z", "O00187")
    assert r.value_nM == 500 and any("needs_human_verification" in n for n in r.notes)


def test_best_affinity_class_and_missing():
    assert best_affinity_class([]) == "missing"
    recs = from_rcsb({"pdb_id": "1", "binding_affinity": [
        {"comp_id": "L", "type": "IC50", "value": 1, "unit": "nM", "reference_sequence_identity": 100}]},
        "L", "K", "P1")
    assert best_affinity_class(recs) == "direct_ic50"
