from protease_pockets.residue_mapping import (align_sequences, best_mapping, compose, cross_check,
                                              domain_identity, regions_to_map)
from protease_pockets.residues import ResidueId


def test_regions_to_map():
    assert regions_to_map([(1, 363, 3), (5, 370, 2)]) == {1: 363, 2: 364, 3: 365, 5: 370, 6: 371}


def test_alignment_maps_offset_sequence():
    unp = "MKTAYIAKQRQISFVKSHFSRQ"
    ent = unp[5:15]
    res = align_sequences(ent, unp)
    assert res.mapping[1] == 6 and res.identity == 1.0


def test_sifts_preferred_when_consistent():
    unp = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
    ent = unp[10:25]
    mapping, info = best_mapping(ent, unp, [(1, 11, 15)])
    assert info["source"].startswith("SIFTS") and mapping[1] == 11


def test_alignment_used_when_sifts_disagrees():
    unp = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
    ent = unp[10:25]
    mapping, info = best_mapping(ent, unp, [(1, 1, 15)])  # wrong offset
    assert "disagreed" in info["source"] and mapping[1] == 11


def test_domain_identity_distinguishes_isoform_like_domains():
    dom1 = "IVGGQKAKPGDFPWQVLILGGTTAAGALLYDNWVLTAAHAVYEQKHDASALDIRMGTLKRLSPHY"
    dom2 = "IYGGRKTSPGDFPWQAMMLGLRVSSAGQWYHNWVLTAAHCVYDNLTVRVLGSHQLLRGPDRNY"
    assert domain_identity(dom1, dom1).identity == 1.0
    assert domain_identity(dom1, dom2).identity < 0.8


def test_compose_with_insertion_codes():
    out = compose({1: 57, 2: 58}, {1: ResidueId("H", 57), 2: ResidueId("H", 60, "A")})
    assert out == {57: ResidueId("H", 57), 58: ResidueId("H", 60, "A")}


def test_cross_check_none_without_overlap():
    assert cross_check({1: 2}, {5: 6}) is None
