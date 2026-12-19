"""Chymotrypsin numbering by alignment, checked at anchors (Spec 4.3 C)."""

import pytest

from protease_pockets.pocket import chymo_numbering as cn

REF = "MFPCDVENWCTHCDQQDIDVQCWEIWCWWPCICVFLQFVEWLVGEWWHNEVDWCYHSVQMRWRNLI"          # fixed, non-periodic (a repeat would make the gap position ambiguous)
TARGET = "WW" + REF[3:30] + "GG" + REF[30:]        # two N-terminal extras, a 2-residue insertion after reference 30


def test_alignment_maps_through_an_insertion():
    mp = cn.align_domains(REF, (4, 66), TARGET, (3, 67))
    assert mp[4] == 3 and mp[30] == 29            # before the insertion
    assert mp[31] == 32                           # target 30-31 are the inserted GG
    assert len(set(mp.values())) == len(mp)


def test_anchor_mismatch_raises():
    mp = cn.align_domains(REF, (4, 66), TARGET, (3, 67))
    with pytest.raises(cn.NumberingError):
        cn.check_anchors(mp, {31: 31}, TARGET, {})
    cn.check_anchors(mp, {31: 32}, TARGET, {})


def test_triad_residue_identity_checked():
    mp = {57: 3}
    with pytest.raises(cn.NumberingError):
        cn.check_anchors(mp, {}, "ASD", {57: "HIS"})
    cn.check_anchors(mp, {}, "ASD", {57: "ASP"})


def test_label_without_equivalent_is_explicit():
    assert cn.label(189, "ASH", 627) == "Ash627 (c189)"
    assert "no chymotrypsin equivalent" in cn.label(None, "TYR", 602)
