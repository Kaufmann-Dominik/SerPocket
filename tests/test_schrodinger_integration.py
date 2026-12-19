"""Integration tests that need the licensed local Schrödinger installation (pytest -m schrodinger)."""

import json
from pathlib import Path

import pytest

from protease_pockets.schrodinger_bridge import Bridge, SchrodingerUnavailable

pytestmark = pytest.mark.schrodinger


@pytest.fixture(scope="module")
def probe(settings):
    try:
        bridge = Bridge(settings.environment.schrodinger)
    except SchrodingerUnavailable:
        pytest.skip("no Schrödinger installation")
    return bridge.run_module("env_probe", {
        "modules": ["schrodinger.structure", "schrodinger.application.prepwizard"],
        "fixture": str(settings.project_root / "tests/fixtures/thrombin_1ppb_site.cif"),
    })


def test_imports(probe):
    assert all(v["ok"] for v in probe["imports"].values())


def test_round_trip_preserves_numbering_icodes_and_ligand(probe):
    rt = probe["round_trip"]
    assert rt["ok"], rt
    for step in rt["steps"]:
        assert step["atoms"] == rt["atoms_in"]
        assert step["residue_names_identical"], step  # ligand 0G6 keeps its identity
        assert "60A" in step["icodes_present"]


def test_asl_icode(probe):
    asl = probe["asl_icode"]
    assert asl['res.num 60 and res.inscode "A"'] == 1
    assert asl["res.num 60 (no icode constraint)"] == asl["residues_with_resnum_60"]


# --------------------------------------------------------------------------- preparation (Phase 2)


@pytest.fixture(scope="module")
def bridge(settings):
    try:
        return Bridge(settings.environment.schrodinger)
    except SchrodingerUnavailable:
        pytest.skip("no Schrödinger installation")


def test_s_opls_is_ffld_16_and_opls_2005_is_14(bridge):
    """Guards the force-field mapping used by the bmin energy check (S-OPLS = OPLS4 choice, never OPLS_2005)."""
    proc = bridge.run_python(
        "from schrodinger import forcefield as f; "
        "print(int(f.opls_name_to_version('S-OPLS')), int(f.opls_name_to_version('OPLS_2005')))")
    assert proc.stdout.split()[-2:] == ["16", "14"], proc.stdout + proc.stderr


def test_compare_detects_a_displacement(settings, bridge, tmp_path):
    from protease_pockets.prep.config import load_het_groups

    fixture = settings.project_root / "tests/fixtures/thrombin_1ppb_site.cif"
    shifted = tmp_path / "shifted.maegz"
    code = (
        "from schrodinger import structure; "
        f"st = next(structure.StructureReader({str(fixture)!r})); "
        "[setattr(a, 'x', a.x + 1.0) for a in st.atom]; "
        f"st.write({str(shifted)!r})")
    proc = bridge.run_python(code)
    assert shifted.is_file(), proc.stderr
    plan = {"target_chains": ["L", "H"], "het_groups": load_het_groups(settings).model_dump(), "ligand": "0G6"}
    base = {"plan": plan, "radius": 5.0, "water_match_distance": 1.0, "chi_report_deg": 30.0, "clash_overlap": 0.4}
    same = bridge.run_module("prep_compare", {**base, "a": {"path": str(fixture), "kind": "prepared"},
                                              "b": {"path": str(fixture), "kind": "prepared"}})
    assert same["protein"]["rmsd_in_place"] == 0.0 and same["ligand"]["rmsd_in_place"] == 0.0
    moved = bridge.run_module("prep_compare", {**base, "a": {"path": str(fixture), "kind": "prepared"},
                                               "b": {"path": str(shifted), "kind": "prepared"}})
    assert abs(moved["protein"]["rmsd_in_place"] - 1.0) < 0.01        # in-place RMSD sees the shift ...
    assert moved["protein"]["rmsd_fitted"] < 0.01                      # ... the fitted RMSD does not
    assert abs(moved["ligand"]["rmsd_in_place"] - 1.0) < 0.01


def test_uniprot_renumbering_removes_insertion_codes(settings, bridge):
    """Per-residue UniProt numbering on the 1PPB fixture (insertion-coded chymotrypsin numbering)."""
    from protease_pockets.prep import cif_facts

    path = settings.project_root / "tests/fixtures/thrombin_1ppb_site.cif"
    ref = cif_facts.choose_reference(cif_facts.unp_references(cif_facts.read_block(path)))
    ref["alignments"] = [a for a in ref["alignments"] if a["chain"] == "H"]   # fixture header of chain L is inconsistent
    rows = cif_facts.residue_map(path, ref)
    code = (
        "import json\nfrom schrodinger import structure\n"
        "from protease_pockets.schrodinger.prep_clean import to_uniprot_numbering\n"
        f"st = next(structure.StructureReader({str(path)!r}))\n"
        f"rows = json.loads({json.dumps(rows)!r})\n"
        "log = []\nto_uniprot_numbering(st, rows, {'H'}, log)\n"
        "ins = sorted({a.inscode.strip() for a in st.atom if a.inscode.strip() and a.chain == 'H'})\n"
        "keys = {r.resnum for r in st.residue if r.isStandardResidue() and r.chain == 'H'}\n"
        "n = sum(1 for r in st.residue if r.isStandardResidue() and r.chain == 'H')\n"
        "print('RESULT', json.dumps({'ins': ins, 'unique': len(keys) == n, 'n': n, 'log': log[0]}))\n")
    proc = bridge.run_python(code)
    line = next(x for x in proc.stdout.splitlines() if x.startswith("RESULT"))
    res = json.loads(line[len("RESULT "):])
    assert res["ins"] == [] and res["unique"], proc.stdout + proc.stderr
    assert "with insertion codes" in res["log"]


# --------------------------------------------------------------------------- copies, peptide ligands, renumbering
# These use the approved structures in data/selected and the cached UniProt entries; skipped when not available.


def _clean(settings, bridge, target, tmp_path):
    from protease_pockets.http_cache import CacheMiss, HttpClient
    from protease_pockets.prep.config import load_het_groups, load_prep_config
    from protease_pockets.prep.plan import build_plan, selected_entry

    try:
        e = selected_entry(settings, target)
    except (FileNotFoundError, KeyError):
        pytest.skip("approved structures not available")
    if not Path(e["cif"]).is_file():
        pytest.skip(f"{e['cif']} missing")
    cfg, _ = load_prep_config(settings, target)
    try:
        plan = build_plan(settings, HttpClient(settings.data_dir / "metadata" / "api_cache", offline=True), cfg,
                          load_het_groups(settings), Path(e["cif"]), target, accession=e["accession"],
                          ligand=e["ligand"], chain=e["chain"])
    except CacheMiss:
        pytest.skip("UniProt cache not available")
    return plan, bridge.run_module("prep_clean", {"plan": plan, "outdir": str(tmp_path)}, timeout=600)


def test_three_copies_reduced_to_the_approved_chain(settings, bridge, tmp_path):
    plan, res = _clean(settings, bridge, "FXIIA", tmp_path)          # 6X0T: chains A, B, C; approved B
    assert plan["copies"]["selected_chain"] == "B"
    assert res["source_chains"] == ["B"]
    assert any("removed copy chains A, C" in x for x in res["log"])
    assert res["ligand"].startswith("UJ7")                           # the ligand of the approved copy


def test_peptide_ligand_is_kept_and_tags_are_not_back_mutated(settings, bridge, tmp_path):
    plan, res = _clean(settings, bridge, "MASP1", tmp_path)          # 7ARX: SFMI-1 is chain C
    assert res["ligand"].startswith("peptide ligand chain C")
    assert "C" not in res["protein_chains"]
    log = "\n".join(res["log"])
    assert "Engineered mutations / differences vs. UniProt: 0" in log   # the expression tag is not 'repaired'
    assert "outside the alignment kept as is" in log


def test_long_chain_names_and_water_numbers(settings, bridge, tmp_path):
    plan, res = _clean(settings, bridge, "CFB", tmp_path)            # 6RAV: chains AAA/BBB, waters numbered like Lys587
    assert res["chain_renames"] == {"AAA": "A", "BBB": "B"}
    assert res["source_chains"] == ["AAA"]
    assert any("Non-polymer residues renumbered" in x for x in res["log"])


def test_glycans_removed_and_sodium_kept(settings, bridge, tmp_path):
    plan, res = _clean(settings, bridge, "C1S", tmp_path / "c1s")        # 8TYP: NAG, NAG, BMA, FUC
    log = "\n".join(res["log"])
    assert log.count("removed glycan") == 4 and "UNKNOWN het" not in log
    plan, res = _clean(settings, bridge, "THROMBIN", tmp_path / "thr")   # 4AX9: Na+ near the ligand stays
    log = "\n".join(res["log"])
    assert "removed glycan NAG" in log and "NA1245" in log


def test_chain_override_cuts_the_disulfide_and_is_logged(settings, bridge, tmp_path):
    plan, res = _clean(settings, bridge, "CHYMOTRYPSIN", tmp_path)       # 6CHA: chain A removed by override
    log = "\n".join(res["log"])
    assert plan["overrides"] == {"remove_chains": ["A"]}
    assert res["source_chains"] == ["B", "C"] and res["protein_chains"] == ["B", "C"]
    assert "disulfide cut: Cys122B loses its partner Cys1A" in log
    assert res["ligand"].startswith("PBA")


def test_hirugen_chain_removed_sodium_kept_and_extra_chains_are_reported(settings, bridge, tmp_path):
    plan, res = _clean(settings, bridge, "THROMBIN", tmp_path)           # 4AX9: chain I = hirudin fragment
    log = "\n".join(res["log"])
    assert plan["overrides"] == {"remove_chains": ["I"]}
    assert "Chains removed by override (justification in the target config): I" in log
    assert "NA1245" in log and "NOTE: polymer chains" not in log
    plan, res = _clean(settings, bridge, "MASP1", tmp_path / "m1")      # the peptide ligand chain is not an "extra" chain
    assert "NOTE: polymer chains" not in "\n".join(res["log"])


# --------------------------------------------------------------------------- derivative files and QC (Phase 3)
# Use the prepared 6CHA run (covalent PBA on Ser195); skipped when the run is not available.


@pytest.fixture(scope="module")
def prepared_6cha(settings):
    import hashlib

    d = settings.data_dir / "prepared" / "CHYMOTRYPSIN" / "run1"
    maegz = d / "CHYMOTRYPSIN_6CHA_prepared_run1.maegz"
    if not (maegz.is_file() and (d / "plan.json").is_file()):
        pytest.skip("prepared CHYMOTRYPSIN run1 not available")
    plan = json.loads((d / "plan.json").read_text())
    return {"dir": d, "maegz": maegz, "plan": plan, "clean": json.loads((d / "clean.json").read_text()),
            "sha": hashlib.sha256(maegz.read_bytes()).hexdigest()}


def test_export_cuts_the_covalent_bond_only_in_the_derivative_files(bridge, prepared_6cha, tmp_path):
    import hashlib

    p = prepared_6cha
    res = bridge.run_module("prep_export", {"prepared": str(p["maegz"]), "original": p["plan"]["cif"], "plan": p["plan"],
                                            "clean": p["clean"], "outdir": str(tmp_path), "prefix": "T",
                                            "uncapped_ligand_elements": ["B"]}, timeout=900)
    assert hashlib.sha256(p["maegz"].read_bytes()).hexdigest() == p["sha"]       # authoritative file untouched
    assert len(res["covalent_bonds_cut"]) == 1 and "SER195" in res["covalent_bonds_cut"][0]["bond"]
    rec = json.loads((tmp_path / "atoms_receptor.json").read_text())
    lig = json.loads((tmp_path / "atoms_ligand.json").read_text())
    assert not any(r["resname"] == "PBA" for r in rec)                            # no ligand in the receptor file
    cap = [r for r in rec if r["origin"] == "export_cap"]
    assert len(cap) == 1 and cap[0]["resname"] == "SER" and cap[0]["resnum"] == 195   # Ser195 OG gets its hydrogen back
    assert not any(r["origin"] == "export_cap" for r in lig) and all(r["resname"] == "PBA" for r in lig)   # B is not capped (D36)
    assert res["ligand"]["formal_charge_before_cut"] == -1 and res["ligand"]["formal_charge_prepared"] == 0
    assert res["covalent_bonds_cut"][0]["H_added_to_ligand"] == 0
    assert res["atom_map"]["unmapped_heavy"] == 0 and res["atom_map"]["built_by_prime"] == 0
    assert (tmp_path / "T_ligand_original.sdf").is_file() and (tmp_path / "atom_map.tsv").is_file()
    assert res["counts"]["complex"] == len(json.loads((tmp_path / "atoms_complex.json").read_text()))


def test_qc_measurements_recognise_the_source_covalent_bond(settings, bridge, prepared_6cha):
    p = prepared_6cha
    m = bridge.run_module("prep_qc", {"prepared": str(p["maegz"]), "original": p["plan"]["cif"], "plan": p["plan"],
                                      "clean": p["clean"], "radius": 5.0, "water_match": 1.0, "clash_overlap": 0.4,
                                      "gap_site_distance": 10.0}, timeout=900)
    bond = m["covalent"]["ligand_protein"]
    assert len(bond) == 1 and bond[0]["present_in_source"] and not m["covalent"]["unexpected"]
    assert all(v["present"] and v["type_ok"] for v in m["triad"].values())
    assert m["valence"]["n_checked"] > 1000 and m["site_waters"]["original"] >= 1


def test_peptide_bond_to_a_residue_outside_the_uniprot_alignment_is_not_unexpected(settings, bridge):
    """FXa chain B: LEU 0B (outside the alignment, author number kept) is bonded to Cys 129; a real peptide bond."""
    d = settings.data_dir / "prepared" / "FXA" / "run1"
    maegz = d / "FXA_2W26_prepared_run1.maegz"
    if not maegz.is_file():
        pytest.skip("prepared FXA run1 not available")
    plan, clean = json.loads((d / "plan.json").read_text()), json.loads((d / "clean.json").read_text())
    m = bridge.run_module("prep_qc", {"prepared": str(maegz), "original": plan["cif"], "plan": plan, "clean": clean,
                                      "radius": 5.0, "water_match": 1.0, "clash_overlap": 0.4, "gap_site_distance": 10.0},
                          timeout=900)
    assert m["covalent"]["unexpected"] == []


@pytest.mark.schrodinger
def test_pocket_interactions_masp2_if_prepared():
    """Phase 4 interaction module on the prepared MASP-2 complex (skipped when the data are absent)."""
    import json

    from protease_pockets.config import PROJECT_ROOT, Settings
    from protease_pockets.schrodinger_bridge import Bridge

    run1 = PROJECT_ROOT / "data" / "prepared" / "MASP2" / "run1"
    plan = run1 / "plan.json"
    prep = run1 / (f"MASP2_{json.loads(plan.read_text())['pdb_id']}_prepared_run1.maegz" if plan.is_file() else "missing")
    if not prep.is_file():
        pytest.skip("MASP2 run1 not prepared")
    s = Settings()
    cfg = s.raw("pockets/default.yaml")["interactions"]
    plan = json.loads((prep.parent / "plan.json").read_text())
    res = Bridge(s.environment.schrodinger).run_module("pocket_interactions", {
        "prepared": str(prep), "ligand_resname": plan["ligand"], "hbond": cfg["hbond"], "contacts": cfg["contacts"],
        "salt_bridge_cutoff": cfg["salt_bridge_cutoff"]})
    kinds = {r["interaction_type"] for r in res["interactions"]}
    assert {"hydrogen_bond", "vdw_contact"} <= kinds
    assert res["sift_error"] is None
    for r in res["interactions"]:
        assert r["ligand_atom_idx"] and r["protein_atom_idx"] and r["protein_residue_name"]


@pytest.mark.schrodinger
def test_align_seed_masp2_c1s_if_prepared():
    """Phase 5 seed (ska) on MASP-2 / C1S: rigid, same frame as the JSON export, catalytic Ser close after the seed."""
    import numpy as np

    from protease_pockets.align.driver import AlignRun
    from protease_pockets.align.kabsch import apply
    from protease_pockets.align.structures import load
    from protease_pockets.config import Settings

    s = Settings()
    for t in ("MASP2", "C1S"):
        if not (s.data_dir / "prepared" / t / "run1" / "export" / "atoms_receptor.json").is_file():
            pytest.skip(f"{t} run1 not exported")
    run = AlignRun(s)
    ref, tgt = load(s.data_dir, "MASP2", "run1"), load(s.data_dir, "C1S", "run1")
    seed = run.seed(ref, tgt)
    assert seed["rigid_residual"] < 1e-3 and seed["frame_check_max_difference"] < 1.5e-3
    og_t = np.array([tgt.residues[("C", 632, "")]["atoms"]["OG"]])
    og_r = np.array(ref.residues[("B", 633, "")]["atoms"]["OG"])
    assert np.linalg.norm(apply(seed["rotation"], seed["translation"], og_t)[0] - og_r) < 2.0
