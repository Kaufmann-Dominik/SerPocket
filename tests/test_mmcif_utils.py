import gzip

import numpy as np

from protease_pockets.mmcif_utils import StructureModel, parse_validation_xml, side_chain_complete
from protease_pockets.residues import ResidueId


def test_thrombin_fixture_insertion_codes_and_numbering(fixtures):
    m = StructureModel(fixtures / "thrombin_1ppb_site.cif")
    for icode in "ABCDEFH":
        assert m.get(ResidueId("H", 60, icode)) is not None
    assert m.get(ResidueId("H", 60, "A")).name == "TYR"
    assert m.get(ResidueId("H", 195)).name == "SER"
    labels = m.label_to_auth("H")
    assert ResidueId("H", 60, "A") in labels.values()
    # label_seq ids are unique per auth residue even with insertion codes
    assert len(set(labels.values())) == len(labels)


def test_covalent_struct_conn_and_ligand(fixtures):
    m = StructureModel(fixtures / "thrombin_1ppb_site.cif")
    lig = [r for r in m.nonpolymer_residues() if r.name == "0G6"]
    assert len(lig) == 1
    cov = [(str(c.b), c.b_atom) for c in m.connections() if c.conn_type == "Covale"]
    assert ("H:195", "OG") in cov and ("H:57", "NE2") in cov


def test_altlocs_occupancy_and_unobserved(fixtures):
    m = StructureModel(fixtures / "synthetic_altloc.cif")
    ser = m.get(ResidueId("A", 11))
    assert ser.altlocs == ["A", "B"]
    # first altloc only: CB/OG counted once
    assert sorted(a.name for a in ser.heavy_atoms()) == ["C", "CA", "CB", "N", "O", "OG"]
    assert side_chain_complete(ser) is True
    assert m.get(ResidueId("A", 12, "A")) is not None  # insertion code in auth numbering
    assert m.unobserved_label_seq("A", "1") == [3]
    lig = m.get(ResidueId("A", 101))
    assert abs(lig.mean_occupancy - 0.5) < 1e-6


def test_residues_within(fixtures):
    m = StructureModel(fixtures / "synthetic_altloc.cif")
    lig = m.get(ResidueId("A", 101))
    near = m.residues_within(lig.coords(), 2.5)
    assert ResidueId("A", 11) in near and ResidueId("A", 13) not in near


def test_parse_validation_xml(tmp_path):
    xml = ('<?xml version="1.0"?><wwPDB-validation-information><Entry PDB-Rfree="0.21" clashscore="3.4"/>'
           '<ModelledSubgroup model="1" chain="H" resnum="60" icode="A" resname="TYR" altcode=" " rsrz="2.5" '
           'rscc="0.91"/><ModelledSubgroup model="1" chain="H" resnum="1" icode=" " resname="0G6" altcode=" " '
           'rscc="0.95" rsr="0.1"/></wwPDB-validation-information>')
    p = tmp_path / "v.xml.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(xml)
    entry, res = parse_validation_xml(p)
    assert entry["PDB-Rfree"] == "0.21"
    assert res[ResidueId("H", 60, "A")][0].rsrz == 2.5
    assert res[ResidueId("H", 1)][0].rscc == 0.95
