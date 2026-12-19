"""DSSP secondary structure: parser, 3-state reduction, clean input (D73)."""

import shutil
from pathlib import Path

import gemmi
import pytest

from protease_pockets.secstruct import annotate, dssp

FIXTURES = Path(__file__).parent / "fixtures"
THREE = {"H": ["H", "G", "I"], "E": ["E", "B"]}



def test_parse_classic_skips_break_and_keeps_insertion_codes():
    rows = dssp.parse_classic(FIXTURES / "dssp_small.dssp")
    assert len(rows) == 6                                     # 7 records, one chain break
    first = rows[0]
    assert (first["chain"], first["resnum"], first["icode"], first["aa"], first["dssp8"]) == ("A", 465, "", "S", "H")
    assert rows[2]["dssp8"] == "-" and rows[2]["acc"] == 198.0
    ins = [(r["resnum"], r["icode"], r["aa"]) for r in rows if r["chain"] == "B"]
    assert ins[:2] == [(0, "A", "K"), (0, "B", "L")]          # FXA Lys0A/Leu0B stay two residues
    assert rows[0]["phi"] is not None


def test_three_state():
    assert [dssp.three_state(s, THREE) for s in "HGIEBTSP-"] == list("HHHEECCCC")


def _peptide_atoms() -> list[dict]:
    """Atom table rows (atoms_receptor.json style): a cap, Ala with H, HIE, an insertion-code pair, a water."""
    rows = [
        ("A", 1, "", "ACE", "CH3", "C", 0.000, 0.000, 0.0, "protein"),
        ("A", 2, "", "ALA", "N", "N", 1.458, 0.000, 0.0, "protein"),
        ("A", 2, "", "ALA", "CA", "C", 2.009, 1.420, 0.0, "protein"),
        ("A", 2, "", "ALA", "C", "C", 3.530, 1.420, 0.0, "protein"),
        ("A", 2, "", "ALA", "O", "O", 4.150, 0.360, 0.0, "protein"),
        ("A", 2, "", "ALA", "H", "H", 1.000, -0.800, 0.0, "protein"),
        ("A", 3, "", "HIE", "N", "N", 4.100, 2.610, 0.0, "protein"),
        ("A", 3, "", "HIE", "CA", "C", 5.550, 2.770, 0.0, "protein"),
        ("A", 3, "", "HIE", "C", "C", 6.020, 4.220, 0.0, "protein"),
        ("A", 3, "", "HIE", "O", "O", 5.230, 5.160, 0.0, "protein"),
        ("A", 4, "A", "LYS", "N", "N", 7.300, 4.400, 0.0, "protein"),
        ("A", 4, "A", "LYS", "CA", "C", 7.900, 5.700, 0.0, "protein"),
        ("A", 4, "A", "LYS", "C", "C", 9.400, 5.600, 0.0, "protein"),
        ("A", 4, "A", "LYS", "O", "O", 10.000, 4.500, 0.0, "protein"),
        ("A", 4, "B", "LEU", "N", "N", 10.000, 6.800, 0.0, "protein"),
        ("A", 4, "B", "LEU", "CA", "C", 11.400, 6.900, 0.0, "protein"),
        ("A", 4, "B", "LEU", "C", "C", 12.000, 8.300, 0.0, "protein"),
        ("A", 4, "B", "LEU", "O", "O", 11.300, 9.300, 0.0, "protein"),
        ("A", 900, "", "HOH", "O", "O", 20.0, 20.0, 20.0, "water"),
    ]
    keys = ["chain", "resnum", "icode", "resname", "name", "element", "x", "y", "z", "role"]
    return [dict(zip(keys, r)) for r in rows]


def test_clean_input_drops_caps_waters_hydrogens(tmp_path):
    out = dssp.write_clean_input(_peptide_atoms(), tmp_path / "c.cif")
    st = gemmi.read_structure(str(out))
    names = [(r.name, r.seqid.num, r.seqid.icode.strip(), r.label_seq) for r in st[0]["A"]]
    assert names == [("ALA", 2, "", 1), ("HIS", 3, "", 2), ("LYS", 4, "A", 3), ("LEU", 4, "B", 4)]
    assert all(a.element.name != "H" for r in st[0]["A"] for a in r)


@pytest.mark.skipif(shutil.which("mkdssp") is None, reason="mkdssp not installed")
def test_mkdssp_round_trip_keeps_insertion_codes(tmp_path):
    cif = dssp.write_clean_input(_peptide_atoms(), tmp_path / "c.cif")
    rows = dssp.parse_classic(dssp.run_mkdssp(cif, tmp_path / "o.dssp", shutil.which("mkdssp")))
    assert [(r["resnum"], r["icode"], r["aa"]) for r in rows] == [(2, "", "A"), (3, "", "H"), (4, "A", "K"),
                                                                  (4, "B", "L")]


def _keys(n):
    return [("A", i, "") for i in range(1, n + 1)]


def _loop_keys(segs, kind="loop"):
    return [[k[1] for k in sg["keys"]] for sg in segs if sg["kind"] == kind]


def test_segments_cfb_170_pattern():
    # CFB 656..682: helix to 658, then G/T/S..., strand from 680; G at both ends belongs to the loop
    ss = "HHH" + "GGGGSTTSTT-SSGGGTS-TT" + "EEE"
    order = _keys(len(ss))
    segs = annotate.segments(order, dict(zip(order, ss)), {"H", "E"})
    assert [sg["kind"] for sg in segs] == ["sse", "loop", "sse"]
    assert _loop_keys(segs) == [list(range(4, 25))] and segs[1]["loop_id"] == "L1"


def test_segments_single_residue_chain_break_and_missing_state():
    order = _keys(6) + [("B", 1, ""), ("B", 2, "")]
    ss = dict(zip(order, ["E", "-", "E", "T", "", "B", "S", "E"]))
    segs = annotate.segments(order, ss, {"H", "E"})
    assert _loop_keys(segs) == [[2], [4], [6], [1]]             # '' splits 4|6, chain change splits A6|B1
    assert [sg["loop_id"] for sg in segs if sg["kind"] == "loop"] == ["L1", "L2", "L3", "L4"]


def _res(atoms_by_key):
    return {k: {"resname": "CYS" if "SG" in a else "XXX", "atoms": a} for k, a in atoms_by_key.items()}


def test_name_loops_anchors_and_unassigned():
    #            1  2  3  4  5  6  7  8  9  10 11 12 13 14 15 16
    ss_list = ["T", "H", "E", "T", "H", "H", "T", "T", "E", "E", "T", "T", "T", "E", "T", "T"]
    order = _keys(len(ss_list))
    ss8 = dict(zip(order, ss_list))
    k = dict(zip(range(1, 17), order))
    atoms = {key: {} for key in order}
    atoms[k[6]] = {"SG": (0.0, 0.0, 0.0)}           # helix Cys (168)
    atoms[k[9]] = {"SG": (2.0, 0.0, 0.0)}           # strand Cys (182)
    atoms[k[12]] = {"SG": (10.0, 0.0, 0.0)}         # Cys191 in the Ser loop
    atoms[k[16]] = {"SG": (12.0, 0.0, 0.0)}         # Cys220
    residues = _res(atoms)
    segs = annotate.segments(order, ss8, {"H", "E"})
    names = annotate.name_loops(segs, ss8, {"His": k[2], "Asp": k[4], "Ser": k[13]}, (k[6], k[9]), residues, 2.5)
    loop_of = {n: [x[1] for x in segs[v["segment"]]["keys"]] if v["segment"] is not None else None
               for n, v in names.items()}
    assert loop_of == {"60-loop": None, "99-loop": [4], "170-loop": [7, 8], "186-loop": [11, 12, 13],
                       "220-loop": [15, 16]}
    assert "lies in H" in names["60-loop"]["note"]


def test_name_loops_shared_segment_is_left_empty():
    ss_list = ["T", "T", "H", "T", "E"]
    order = _keys(5)
    ss8 = dict(zip(order, ss_list))
    atoms = {key: {} for key in order}
    atoms[order[2]] = {"SG": (0.0, 0.0, 0.0)}
    atoms[order[4]] = {"SG": (2.0, 0.0, 0.0)}
    segs = annotate.segments(order, ss8, {"H", "E"})
    names = annotate.name_loops(segs, ss8, {"His": order[0], "Asp": order[1], "Ser": None},
                                (order[2], order[4]), _res(atoms), 2.5)
    assert names["60-loop"]["segment"] is None and "shared" in names["60-loop"]["note"]
    assert names["170-loop"]["segment"] is not None
    assert names["220-loop"]["note"] == "186-loop not assigned"


def test_nearest_asp_by_geometry():
    his, d1, d2 = ("A", 1, ""), ("A", 2, ""), ("A", 3, "")
    res = {his: {"atoms": {"ND1": (0.0, 0.0, 0.0)}}, d1: {"atoms": {"OD1": (8.0, 0.0, 0.0)}},
           d2: {"atoms": {"OD2": (2.7, 0.0, 0.0)}}}
    assert annotate.nearest_asp(res, his, [d1, d2]) == d2


def test_disulfides_by_sg_distance():
    res = {("A", 1, ""): {"resname": "CYX", "atoms": {"SG": (0.0, 0.0, 0.0)}},
           ("A", 5, ""): {"resname": "CYS", "atoms": {"SG": (2.03, 0.0, 0.0)}},
           ("A", 9, ""): {"resname": "CYS", "atoms": {"SG": (6.0, 0.0, 0.0)}},
           ("B", 2, ""): {"resname": "CYS", "atoms": {"SG": (0.0, 1.0, 0.0)}}}
    assert annotate.disulfides(res, list(res), 2.5) == [(("A", 1, ""), ("A", 5, ""))]


def test_reference_pocket_uses_artifact_match_condition():
    head = "masp2_residue,target_residue,fit_status,blosum62\n"
    rows = ["B:528:,A:10:,fit,4", "B:529:,A:11:,outlier,6", "B:607:,unmapped,,", "B:608:,A:13:,unmapped,1",
            "B:611:,A:14:,fit,"]
    got = annotate.reference_pocket("T", "MASP2", {}, head + "\n".join(rows) + "\n")
    assert got == {("A", 10, ""): "B:528:", ("A", 11, ""): "B:529:"}     # outliers count, unmapped/no BLOSUM do not


def _trace(n, start=0.0):
    import numpy as np
    return np.array([[start + 3.8 * k, 0.0, 0.0] for k in range(n)])


def test_align_ca_finds_insertion_by_geometry():
    import numpy as np
    from protease_pockets.secstruct.structalign import align_ca

    ref = _trace(10)
    # target: residues 0-4 on top of ref 0-4, a 3-residue excursion away from the trace, then on top of ref 5-9
    loop = np.array([[15.2, 8.0, 0.0], [17.0, 11.0, 0.0], [18.0, 8.0, 0.0]])
    tgt = np.vstack([ref[:5], loop, ref[5:]])
    path = align_ca(ref, tgt)
    matched = [(i, j) for i, j in path if i is not None and j is not None]
    assert matched == [(k, k) for k in range(5)] + [(k, k + 3) for k in range(5, 10)]
    assert [j for i, j in path if i is None] == [5, 6, 7]
