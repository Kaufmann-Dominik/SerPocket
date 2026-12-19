"""Pocket similarity score of step 5 (src/protease_pockets/score/similarity.py); no data directory needed."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from protease_pockets.config import ConfigError
from protease_pockets.score import similarity as sim

FIXTURE = Path(__file__).parent / "fixtures" / "pocket_cells_9D40.json"
D_LIM = 3.0


def _res(cell, bself=4):
    return {"blosum_self": bself, "cells": {"T": cell}}


def test_geo_score_is_flat_to_the_plateau_then_linear_to_the_correspondence_limit():
    for d in (0.0, 0.5, 1.0):
        assert sim.geo_score(d, 1.0, D_LIM) == 1.0
    assert sim.geo_score(2.0, 1.0, D_LIM) == pytest.approx(0.5)
    assert sim.geo_score(3.0, 1.0, D_LIM) == 0.0
    assert sim.geo_score(3.48, 1.0, D_LIM) == 0.0          # the fit can move a pair past the limit
    assert sim.geo_score(2.0, 0.5, D_LIM) == pytest.approx(0.4)


def test_sequence_term_is_blosum_normalised_by_the_self_score():
    """A conserved Trp (BLOSUM 11) and a conserved Ser (BLOSUM 4) must both reach 1."""
    assert sim.seq_score(11, 11) == pytest.approx(1.0)
    assert sim.seq_score(4, 4) == pytest.approx(1.0)
    assert sim.seq_score(2, 4) == pytest.approx(0.75)
    assert sim.seq_score(-9, 4) == 0.0                       # floor at 0


def test_position_score_mixes_sequence_and_geometry():
    # seq = (0+4)/(4+4) = 0.5, geo = (3 - 2)/(3 - 1) = 0.5
    assert sim.position_score({"status": "outlier", "bl": 0, "d": 2.0}, 4, 0.5, 1.0, D_LIM) == pytest.approx(0.5)
    assert sim.position_score({"status": "fit", "bl": -4, "d": 5.0}, 4, 0.5, 1.0, D_LIM) == 0.0
    assert sim.position_score({"status": "unmapped"}, 4, 0.5, 1.0, D_LIM) == 0.0


def test_unmapped_scores_zero_and_stays_in_the_denominator():
    """Dropping unmapped positions would reward poor coverage, so they count as 0 in a plain mean."""
    res = [_res({"status": "unmapped"}), _res({"status": "fit", "bl": 6, "d": 0.0}, bself=6)]
    parts = sim.score_parts(res, "T", 0.5, 1.0, D_LIM)
    assert parts["score"] == pytest.approx(0.5)
    assert parts["n_unmapped"] == 1
    assert parts["sequence_part"] + parts["geometry_part"] == pytest.approx(parts["score"])


def test_identical_pocket_scores_one_at_every_setting():
    res = [_res({"status": "fit", "bl": 4, "d": 0.0}), _res({"status": "fit", "bl": 11, "d": 0.0}, bself=11)]
    for p in sim.grid({"w": [0.0, 1.0], "d0": [0.5, 1.5]}, 5):
        assert sim.similarity(res, "T", p["w"], p["d0"], D_LIM) == pytest.approx(1.0)


def test_grid_covers_the_box_with_end_points():
    g = sim.grid({"w": [0.0, 1.0], "d0": [0.5, 1.5]}, 21)
    assert len(g) == 441
    assert min(p["d0"] for p in g) == 0.5 and max(p["d0"] for p in g) == 1.5
    assert min(p["w"] for p in g) == 0.0 and max(p["w"] for p in g) == 1.0
    assert len({(round(p["w"], 9), round(p["d0"], 9)) for p in g}) == 441


def test_rank_stability_reports_span_median_and_control():
    # A is identical everywhere, B differs in sequence only, C is unmapped everywhere: A > B > C in every setting.
    res = [{"blosum_self": 4, "cells": {"A": {"status": "fit", "bl": 4, "d": 0.0},
                                        "B": {"status": "fit", "bl": 0, "d": 0.0},
                                        "C": {"status": "unmapped"}}} for _ in range(3)]
    st = sim.rank_stability(res, ["A", "B", "C"], sim.grid({"w": [0.1, 0.9], "d0": [0.5, 1.5]}, 3), D_LIM)
    assert (st["A"]["best_rank"], st["A"]["worst_rank"], st["A"]["share_rank1"]) == (1, 1, 1.0)
    assert st["C"]["best_rank"] == st["C"]["worst_rank"] == 3 and st["C"]["share_last"] == 1.0
    assert st["B"]["median_rank"] == 2
    assert st["A"]["score_min"] == st["A"]["score_max"] == pytest.approx(1.0)
    assert st["B"]["score_min"] < st["B"]["score_max"]          # w changes B, not A


def test_pairs_swapped_and_sensitivity():
    assert sim.pairs_swapped(["A", "B", "C"], ["A", "B", "C"]) == 0.0
    assert sim.pairs_swapped(["A", "B", "C"], ["C", "B", "A"]) == 1.0
    # B wins on geometry, A on sequence: w turns the ranking, d0 does not (both distances are on the plateau)
    res = [{"blosum_self": 4, "cells": {"A": {"status": "fit", "bl": 4, "d": 2.5},
                                        "B": {"status": "fit", "bl": -4, "d": 0.2}}}]
    out = {x["parameter"]: x["share_pairs_swapped"]
           for x in sim.sensitivity(res, ["A", "B"], {"w": 0.5, "d0": 1.0}, {"w": [0, 1], "d0": [0.5, 1.5]}, D_LIM)}
    assert out == {"w": 1.0, "d0": 0.0}


def test_regression_against_the_published_unweighted_score():
    """The 9D40 pocket of version 1.0.0: the score must equal the former page's unweighted score (alpha = 0)."""
    data = json.loads(FIXTURE.read_text())
    res = data["residues"]
    assert len(res) == 19
    expected = {  # w = 0.5, d0 = 1.0 A
        "MASP1": 0.8232633040935673, "C1S": 0.797364393939394, "FXA": 0.7263032562466772,
        "THROMBIN": 0.7862874667729931, "CHYMOTRYPSIN": 0.7777920255183413, "FXIA": 0.7539214380648591,
        "FXIIA": 0.7952097155768209, "CFB": 0.6825820972886764, "CFD": 0.5966548910154174}
    for t, v in expected.items():
        assert sim.similarity(res, t, 0.5, 1.0, D_LIM) == pytest.approx(v, abs=1e-12)
    assert sim.similarity(res, "THROMBIN", 0.3, 0.7, D_LIM) == pytest.approx(0.8011171139310727, abs=1e-12)
    order = [t for t, _ in sim.ranking(res, data["targets"], 0.5, 1.0, D_LIM)]
    assert order[0] == "MASP1" and order[-1] == "CFD"


def test_later_steps_must_use_the_reference_of_targets_yaml(settings):
    assert settings.check_reference(settings.reference_target, "test") == "MASP2"
    with pytest.raises(ConfigError, match="reference_target"):
        settings.check_reference("FXA", "config/score/default.yaml")
