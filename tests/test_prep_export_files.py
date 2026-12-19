"""PDB/mmCIF export from the atom tables and the round-trip check (Spec 3.2)."""

import json

from protease_pockets.prep import export_files


def row(chain, num, icode, res, name, el, x, y, z, role="protein", charge=0):
    return {"chain": chain, "resnum": num, "icode": icode, "resname": res, "name": name, "element": el,
            "x": x, "y": y, "z": z, "charge": charge, "bfactor": 10.0, "role": role}


ROWS = [row("A", 60, "A", "SER", "N", "N", 1.0, 2.0, 3.0), row("A", 60, "A", "SER", "CA", "C", 2.0, 2.0, 3.0),
        row("A", 60, "A", "SER", "HG", "H", 2.5, 3.0, 3.5), row("A", 61, "", "LYS", "NZ", "N", 5.0, 5.0, 5.0, charge=1),
        row("A", 511, "", "HOH", "O", "O", 9.0, 9.0, 9.0, "water"), row("A", 511, "", "HOH", "H1", "H", 9.5, 9.0, 9.0, "water"),
        row("L", 1, "", "LIG", "C1", "C", 0.0, 0.0, 0.0, "ligand"), row("L", 1, "", "LIG", "O1", "O", 1.2, 0.0, 0.0, "ligand", -1)]


def test_both_formats_survive_the_round_trip(tmp_path):
    (tmp_path / "atoms_complex.json").write_text(json.dumps(ROWS))
    res = export_files.write_all(tmp_path, "T_1ABC", {"complex": "complex"})["complex"]
    for fmt in ("pdb", "mmcif"):
        assert res[fmt]["faithful_coordinates"], res[fmt]
        assert res[fmt]["atoms"] == len(ROWS)
    assert res["mmcif"]["charge_mismatches"] == 0                      # formal charges are kept by mmCIF
    assert "bond orders" in res["pdb"]["not_stored"][0]


def test_hydrogens_stay_with_their_residue_and_icode_is_kept(tmp_path):
    (tmp_path / "atoms_complex.json").write_text(json.dumps(ROWS))
    export_files.write_all(tmp_path, "T_1ABC", {"complex": "complex"})
    import gemmi

    st = gemmi.read_structure(str(tmp_path / "T_1ABC_complex.cif"))
    ser = next(r for r in st[0]["A"] if r.name == "SER")
    assert ser.seqid.icode == "A" and [a.name for a in ser] == ["N", "CA", "HG"]
    assert not any(r.name == "UNK" for c in st[0] for r in c)


def test_a_modified_file_is_reported_as_not_faithful(tmp_path):
    (tmp_path / "atoms_complex.json").write_text(json.dumps(ROWS))
    export_files.write_all(tmp_path, "T_1ABC", {"complex": "complex"})
    pdb = tmp_path / "T_1ABC_complex.pdb"
    lines = [ln for ln in pdb.read_text().splitlines() if " HG " not in ln]     # drop one atom
    pdb.write_text("\n".join(lines) + "\n")
    res = export_files.round_trip(ROWS, pdb, "pdb")
    assert not res["faithful_coordinates"] and "atom count" in res["reasons"][0]


def test_long_residue_names_get_a_pdb_alias_and_the_cif_keeps_the_name(tmp_path):
    rows = [row("A", 1, "", "SER", "N", "N", 1.0, 2.0, 3.0),
            row("B", 703, "", "A1A1Z", "C1", "C", 0.0, 0.0, 0.0, "ligand"), row("B", 703, "", "A1A1Z", "O1", "O", 1.2, 0.0, 0.0, "ligand")]
    assert export_files.pdb_aliases(rows) == {"A1A1Z": "A1A"}
    (tmp_path / "atoms_complex.json").write_text(json.dumps(rows))
    res = export_files.write_all(tmp_path, "T", {"complex": "complex"})["complex"]
    assert res["pdb"]["faithful_coordinates"] and res["pdb"]["residue_name_aliases"] == {"A1A1Z": "A1A"}
    assert res["mmcif"]["faithful_coordinates"] and "A1A1Z" in (tmp_path / "T_complex.cif").read_text()


def test_alias_does_not_collide_with_an_existing_name():
    rows = [row("A", 1, "", "A1A", "C1", "C", 0, 0, 0), row("A", 2, "", "A1A1Z", "C1", "C", 1, 1, 1)]
    assert export_files.pdb_aliases(rows)["A1A1Z"] not in {"A1A"}
