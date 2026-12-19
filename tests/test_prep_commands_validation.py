import copy

from protease_pockets.prep import prepwizard_cmd
from protease_pockets.prep.config import load_prep_config
from protease_pockets.prep.reporting import log_findings
from protease_pockets.prep.validation import evaluate_run_to_run, evaluate_vs_original


def _cfg(settings):
    return load_prep_config(settings)[0]


def test_force_field_always_explicit_s_opls(settings):
    args = prepwizard_cmd.refine_args(_cfg(settings), "in.maegz", "out.maegz", "refine")
    assert args[args.index("-f") + 1] == "S-OPLS"
    assert "OPLS_2005" not in args
    assert args[args.index("-rmsd") + 1] == "0.3"
    assert args[args.index("-propka_pH") + 1] == "7.4"
    assert "-keepfarwat" in args and "-nopreprocess" in args


def test_preprocess_skips_protassign_and_minimisation(settings):
    args = prepwizard_cmd.preprocess_args(_cfg(settings), "c.maegz", "o.maegz", "s.fasta", "pre")
    for flag in ("-noprotassign", "-norefine", "-fillloops", "-fillsidechains", "-addOXT", "-keepfarwat", "-WAIT"):
        assert flag in args
    assert args[args.index("-fasta_file") + 1] == "s.fasta"
    assert args[args.index("-epik_pH") + 1] == "7.4" and args[args.index("-epik_pHt") + 1] == "0.5"


def test_delete_far_waters_and_toggles(settings):
    cfg = copy.deepcopy(_cfg(settings))
    cfg.waters.policy = "delete_far"
    cfg.preprocessing.fill_loops = False
    cfg.preprocessing.add_hydrogens = False
    cfg.refinement.propka = False
    pre = prepwizard_cmd.preprocess_args(cfg, "a", "b", "f", "j")
    assert "-preprocess_watdist" in pre and "-keepfarwat" not in pre and "-fillloops" not in pre and "-retain_h" in pre
    ref = prepwizard_cmd.refine_args(cfg, "a", "b", "j")
    assert "-nopropka" in ref and "-watdist" in ref


def test_log_findings():
    text = """Assigned the following bonds (format: atom1, atom2, order):
     3758  3759 2
Fixing common structure mistakes...
Filling missing loops using Prime...
Attempting to build 1 missing loops with Knowledge-Based Method
    B:463 -- B:465   G
Severe clashes still exist, discard this model...
The first 3 models have clashes, going to accept this model anyway...
Side chain atoms missing for VAL A:364:  CG1,  CG2
CCD template assignment failed for HET "CYS " due to:
"""
    f = log_findings(text)
    assert f["loops_built"] == [{"from": "B:463", "to": "B:465", "sequence": "G"}]
    assert f["bond_orders_assigned_by_geometry"] == ["3758  3759 2"]
    assert f["loop_models_discarded_for_clashes"] == 1 and f["loop_models_accepted_with_clashes"] == 1
    assert f["side_chains_rebuilt"][0]["residue"] == "VAL A:364"
    assert len(f["ccd_failures"]) == 1


def _cmp(**over):
    lig = {"inchi": "I", "heavy_bonds": ["C1-C2"], "formal_charge": 0, "stereocentres": [], "smiles_heavy": "S"}
    c = {"protein": {"rmsd_in_place": 0.29, "rmsd_fitted": 0.29, "n_atoms": 10},
         "binding_site": {"rmsd_in_place": 0.19, "n_residues": 3, "radius": 5.0},
         "ligand": {"rmsd_in_place": 0.25, "n_atoms_matched": 3, "n_heavy_a": 3, "identity_a": lig, "identity_b": dict(lig)},
         "disulfides": {"a": ["1-2"], "b": ["1-2"], "identical": True}, "residues_only_in_a": [], "residues_only_in_b": [],
         "protonation": [{"residue": "HIS1", "a": "HID", "b": "HID", "site": True, "differs": False}],
         "waters": {"n_a": 5, "n_b": 5, "retained": 5, "lost": 0, "new": 0, "max_shift": 0.1},
         "torsions_over_threshold": [], "clashes": {"a": {"count": 1, "worst": []}, "b": {"count": 0, "worst": []}}}
    c.update(over)
    return c


def test_vs_original_passes_and_fails(settings):
    cfg = _cfg(settings)
    checks, _ = evaluate_vs_original(_cmp(), cfg)
    assert all(c.passed for c in checks)
    bad = _cmp(protein={"rmsd_in_place": 0.8, "rmsd_fitted": 0.8, "n_atoms": 10},
               disulfides={"a": ["1-2"], "b": [], "identical": False}, residues_only_in_a=["55"])
    failed = {c.name for c in evaluate_vs_original(bad, cfg)[0] if not c.passed}
    assert "protein heavy-atom RMSD to original (A)" in failed
    assert "disulfide connectivity identical to original" in failed
    assert "no residue of the original lost" in failed


def test_tautomer_difference_is_reported_not_hidden(settings):
    cmp = _cmp()
    cmp["ligand"]["identity_b"]["smiles_heavy"] = "OTHER"
    checks, _ = evaluate_vs_original(cmp, _cfg(settings))
    lig = next(c for c in checks if c.name.startswith("ligand identity"))
    assert lig.passed and "tautomer" in lig.comment
    rr = evaluate_run_to_run(cmp, _cfg(settings))[0]
    assert not next(c for c in rr if c.name.startswith("ligand identity")).passed   # run-to-run must be identical


def test_protonation_change_of_the_ligand_is_not_a_failure_but_reported(settings):
    cmp = _cmp()
    cmp["ligand"]["identity_b"].update(formal_charge=1, n_h=20, smiles_heavy="[NH2+]")   # amidine protonated at pH 7.4
    cmp["ligand"]["identity_b"]["inchi"] = "InChI=1S/C1/c1/h1/p+1"                      # /h and /p layers differ
    cmp["ligand"]["identity_a"]["inchi"] = "InChI=1S/C1/c1/h1"
    checks, _ = evaluate_vs_original(cmp, _cfg(settings))
    lig = next(c for c in checks if c.name.startswith("ligand identity"))
    assert lig.passed and "protonation state differs" in lig.comment


def test_ligand_skeleton_change_still_fails(settings):
    cmp = _cmp()
    cmp["ligand"]["identity_b"]["heavy_bonds"] = ["C1-C2", "C2-C3"]       # a new bond that is not a terminal OXT
    assert not next(c for c in evaluate_vs_original(cmp, _cfg(settings))[0] if c.name.startswith("ligand identity")).passed
    cmp = _cmp()
    cmp["ligand"]["identity_a"]["inchi"] = "InChI=1S/C1/c1/t2-/m0/s1"      # different stereo layer
    cmp["ligand"]["identity_b"]["inchi"] = "InChI=1S/C1/c1/t2-/m1/s1"
    assert not next(c for c in evaluate_vs_original(cmp, _cfg(settings))[0] if c.name.startswith("ligand identity")).passed


def test_added_terminal_oxt_of_a_peptide_ligand_is_allowed(settings):
    cmp = _cmp()
    cmp["ligand"]["identity_a"]["stereocentres"] = ["1:R", "2:S"]
    cmp["ligand"]["identity_b"]["stereocentres"] = ["1:R", "2:S"]
    cmp["ligand"]["identity_b"]["heavy_bonds"] = ["C1-C2", "12:C-12:OXT"]
    cmp["ligand"]["identity_b"]["inchi"] = "InChI=1S/other"
    lig = next(c for c in evaluate_vs_original(cmp, _cfg(settings))[0] if c.name.startswith("ligand identity"))
    assert lig.passed and "OXT" in lig.comment


def test_run_to_run_detects_site_protonation_and_waters(settings):
    cmp = _cmp(protonation=[{"residue": "HIS1", "a": "HID", "b": "HIP", "site": True, "differs": True}],
               waters={"n_a": 5, "n_b": 5, "retained": 4, "lost": 1, "new": 1, "max_shift": 0.2},
               protein={"rmsd_in_place": 0.0, "rmsd_fitted": 0.0, "n_atoms": 10})
    cmp["ligand"]["rmsd_in_place"] = 0.0
    failed = {c.name for c in evaluate_run_to_run(cmp, _cfg(settings))[0] if not c.passed}
    assert failed == {"binding-site protonation identical", "waters identical (count and positions)"}


def test_protonation_without_hydrogens_in_the_original_is_not_a_difference(settings):
    from protease_pockets.prep.validation import evaluate_vs_original

    cmp = _cmp(protonation=[{"residue": "HIS1", "a": None, "b": "HIP", "site": True, "comparable": False, "differs": False},
                            {"residue": "ASP2", "a": "ASP-", "b": "ASH", "site": True, "comparable": True, "differs": True}])
    _, info = evaluate_vs_original(cmp, _cfg(settings))
    assert info["protonation_not_comparable"] == 1
    assert [p["residue"] for p in info["protonation_differences"]] == ["ASP2"]
