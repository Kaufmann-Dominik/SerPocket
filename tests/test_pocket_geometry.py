"""Distance pockets and cutoff sensitivity (Spec 4.3 A/B, 4.4)."""

import pytest

from protease_pockets.pocket import geometry


def atom(role, chain, num, name, el, x, resname="ALA", icode=""):
    return {"role": role, "chain": chain, "resnum": num, "icode": icode, "resname": resname, "name": name, "element": el,
            "x": x, "y": 0.0, "z": 0.0}


ATOMS = [atom("ligand", "A", 900, "C1", "C", 0.0, "LIG"), atom("ligand", "A", 900, "H1", "H", 0.5, "LIG"),
         atom("protein", "B", 10, "CA", "C", 3.5),                     # exactly 3.5 A: inside every cutoff >= 3.5
         atom("protein", "B", 11, "CB", "C", 4.2), atom("protein", "B", 11, "HB", "H", 1.0),   # H is very close but ignored
         atom("protein", "B", 12, "CG", "C", 5.9), atom("protein", "B", 60, "CA", "C", 7.0, icode="A"),
         atom("water", "A", 800, "O", "O", 2.0, "HOH")]


def test_heavy_atoms_only_and_inclusive_cutoff():
    mind = geometry.min_distances(ATOMS)
    assert set(mind) == {("B", 10, ""), ("B", 11, ""), ("B", 12, ""), ("B", 60, "A")}   # water/ligand excluded
    assert mind[("B", 11, "")]["min_distance"] == pytest.approx(4.2)                    # the close hydrogen does not count
    assert geometry.pocket(mind, 3.5) == [("B", 10, "")]
    assert geometry.pocket(mind, 4.0) == [("B", 10, "")]
    assert geometry.pocket(mind, 4.5) == [("B", 10, ""), ("B", 11, "")]
    assert geometry.pocket(mind, 6.0) == [("B", 10, ""), ("B", 11, ""), ("B", 12, "")]


def test_sensitivity_core_and_jaccard():
    s = geometry.sensitivity(geometry.min_distances(ATOMS), [3.5, 4.0, 4.5, 5.0], 4.0)
    assert s["core"] == [("B", 10, "")]
    assert s["union"] == [("B", 10, ""), ("B", 11, "")]
    assert s["fraction_stable"] == 0.5
    rows = {r["cutoff"]: r for r in s["rows"]}
    assert rows[4.0]["jaccard_vs_reference"] == 1.0 and rows[4.5]["jaccard_vs_reference"] == 0.5
    assert rows[4.5]["added_vs_reference"] == [("B", 11, "")]


def test_ligand_required():
    with pytest.raises(ValueError):
        geometry.min_distances([a for a in ATOMS if a["role"] != "ligand"])
