import pytest

from protease_pockets.residues import ResidueId, residues_asl


@pytest.mark.parametrize("text,expected", [
    ("A:195", ResidueId("A", 195, "")),
    ("H:60A", ResidueId("H", 60, "A")),
    ("H:60:A", ResidueId("H", 60, "A")),
    ("L:-3", ResidueId("L", -3, "")),
])
def test_parse(text, expected):
    assert ResidueId.parse(text) == expected


def test_str_round_trip():
    for text in ("A:195", "H:60A", "B:1H"):
        assert str(ResidueId.parse(text)) == text


def test_placeholder_icodes_normalised():
    assert ResidueId("A", 5, "?").icode == ""
    assert ResidueId("A", 5, ".").icode == ""
    assert ResidueId("A", 5, " ") == ResidueId("A", 5)


def test_sorting_respects_insertion_codes():
    ids = [ResidueId("H", 61), ResidueId("H", 60, "B"), ResidueId("H", 60), ResidueId("H", 60, "A")]
    assert [r.number_label for r in sorted(ids)] == ["60", "60A", "60B", "61"]


def test_asl_always_constrains_insertion_code():
    assert ResidueId("H", 60, "A").asl() == '(chain.name "H" and res.num 60 and res.inscode "A")'
    assert 'res.inscode " "' in ResidueId("H", 57).asl()
    assert residues_asl([ResidueId("A", 1), ResidueId("A", 2)]).count(" or ") == 1


def test_bad_input():
    with pytest.raises(ValueError):
        ResidueId.parse("195")
    with pytest.raises(ValueError):
        residues_asl([])
