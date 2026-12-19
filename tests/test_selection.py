import pytest

from protease_pockets.structure_selection import kendall_tau, rank, robustness, select_target, subscores

from .selection_helpers import annotation, candidate, evidence, resolved, target


@pytest.fixture
def cfg(settings):
    return settings.selection


def _select(cfg, anns, cands, ev, tgt=None, res=None, overrides=()):
    tgt = tgt or target()
    return select_target(tgt, res or resolved(), cands, [{"pdb_id": c["pdb_id"], "accession": c["polymers"][0]["uniprot"][0],
                                                           "passes": True} for c in cands], anns, ev, cfg, list(overrides))


def test_ineligible_excluded_before_scoring(cfg):
    anns = [annotation("1AAA"), annotation("1BBB", issues=["catalytic triad mutated: SER→ALA A:195"]),
            annotation("1CCC", issues=["zymogen / inactive precursor: x"])]
    cands = [candidate("1AAA", res=2.4), candidate("1BBB", res=1.0), candidate("1CCC", res=1.0)]
    sel = _select(cfg, anns, cands, evidence({}))
    g = sel["groups"]["P1"]
    assert g["ranking"] == ["1AAA"] and sel["selected"] == "1AAA"
    bad = {r["pdb_id"]: r for r in sel["rows"] if not r["eligible"]}
    assert "triad" in bad["1BBB"]["reasons"][0] and "zymogen" in bad["1CCC"]["reasons"][0]


def test_highest_resolution_does_not_win_alone(cfg):
    anns = [annotation("1HIR"), annotation("1DRG")]
    cands = [candidate("1HIR", res=1.1), candidate("1DRG", res=2.0)]
    ev = evidence({"1HIR": ("missing", "other"), "1DRG": ("direct_ki_kd", "approved")})
    sel = _select(cfg, anns, cands, ev)
    assert sel["selected"] == "1DRG"


def test_missing_data_scores_zero_and_is_flagged(cfg):
    ann, cand = annotation("1AAA", rscc=None), candidate("1AAA", rfree=None)
    scores, comp, missing = subscores(ann, cand, None, cfg)
    assert "affinity" in missing and "ligand.rscc" in missing and "pocket.rfree" in missing
    assert scores["affinity"] == 0.0 and comp["pocket"]["rfree"] is None


def test_class_factors_penalise_covalent_and_polypeptide(cfg):
    base = subscores(annotation("1A"), candidate("1A"), None, cfg)[0]["ligand"]
    cov = subscores(annotation("1B", ligand_class="covalent_small_molecule", covalent=True), candidate("1B"), None, cfg)[0]["ligand"]
    pep = subscores(annotation("1C", ligand_class="polypeptide_inhibitor", kind="polypeptide"), candidate("1C"), None, cfg)[0]["ligand"]
    assert cov == pytest.approx(0.7 * base) and pep == pytest.approx(0.5)


def test_fragment_without_evidence_is_ineligible(cfg):
    anns = [annotation("1FRG", ligand_class="fragment_like", heavy=9)]
    sel = _select(cfg, anns, [candidate("1FRG")], evidence({}))
    assert not sel["rows"][0]["eligible"] and "fragment" in sel["rows"][0]["reasons"][0]
    sel = _select(cfg, anns, [candidate("1FRG")], evidence({"1FRG": ("direct_ki_kd", "experimental")}))
    assert sel["rows"][0]["eligible"]


def test_resolution_limit_and_override(cfg):
    anns, cands = [annotation("3LOW")], [candidate("3LOW", res=3.2)]
    assert not _select(cfg, anns, cands, evidence({}))["rows"][0]["eligible"]
    ov = [{"target": "TGT", "pdb_id": "3LOW", "rule": "resolution", "action": "allow", "justification": "only option"}]
    row = _select(cfg, anns, cands, evidence({}), overrides=ov)["rows"][0]
    assert row["eligible"] and any("override" in f for f in row["flags"])


def test_no_padding_and_minimum_flag(cfg):
    sel = _select(cfg, [annotation("1AAA")], [candidate("1AAA")], evidence({}))
    g = sel["groups"]["P1"]
    assert g["shortlist"] == ["1AAA"] and g["shortlist_below_minimum"]


def test_pending_entity_decision_ranks_entities_separately(cfg):
    tgt = target(entities=("P1", "P2"), pending=True)
    anns = [annotation("1AAA", acc="P1"), annotation("2BBB", acc="P2")]
    cands = [candidate("1AAA", acc="P1"), candidate("2BBB", acc="P2")]
    sel = _select(cfg, anns, cands, evidence({}), tgt=tgt, res=resolved(("P1", "P2")))
    assert sel["status"] == "pending_entity_decision" and sel["selected"] is None
    assert sel["groups"]["P1"]["selected"] == "1AAA" and sel["groups"]["P2"]["selected"] == "2BBB"


def test_deterministic_tie_break(cfg):
    rows = [{"pdb_id": p, "resolution": 2.0, "scores": {k: 0.5 for k in ("pocket", "ligand", "affinity", "drug", "resolution")}}
            for p in ("2BBB", "1AAA")]
    assert rank(rows, dict(cfg.scoring.weights)) == ["1AAA", "2BBB"]


def test_robustness_reproducible(cfg):
    anns = [annotation(p) for p in ("1AAA", "1BBB", "1CCC")]
    cands = [candidate("1AAA", res=1.5), candidate("1BBB", res=1.6), candidate("1CCC", res=2.4)]
    ev = evidence({"1BBB": ("direct_ic50", "experimental")})
    a = _select(cfg, anns, cands, ev)["groups"]["P1"]["robustness"]
    b = _select(cfg, anns, cands, ev)["groups"]["P1"]["robustness"]
    assert a == b and a["dirichlet"]["samples"] == cfg.robustness.dirichlet_samples
    assert 0 <= a["baseline_top1_frequency"] <= 1


def test_kendall_tau():
    assert kendall_tau(["a", "b", "c"], ["a", "b", "c"]) == 1.0
    assert kendall_tau(["a", "b", "c"], ["c", "b", "a"]) == -1.0


def test_irrelevant_drug_scores_zero(cfg):
    from protease_pockets.structure_selection import subscores

    ann, cand = annotation("1AAA"), candidate("1AAA")
    ev_rel = {"drug": {"status": "approved", "relevant_to_target": True}, "affinity_class": "missing"}
    ev_unrel = {"drug": {"status": "approved", "relevant_to_target": False}, "affinity_class": "missing"}
    assert subscores(ann, cand, ev_rel, cfg)[0]["drug"] == 1.0
    assert subscores(ann, cand, ev_unrel, cfg)[0]["drug"] == 0.0
