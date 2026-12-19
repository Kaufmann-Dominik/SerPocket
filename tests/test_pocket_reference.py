"""Reference-pocket rule D39/D40 and the interaction records."""

from protease_pockets.pocket import assemble

QUAL = ["hydrogen_bond", "hydrophobic", "vdw_contact", "pi_pi"]


def inter(kind, num, chain="B", icode=""):
    return {"interaction_type": kind, "protein_chain": chain, "protein_residue_number": num, "protein_icode": icode,
            "ligand_atom_idx": [1], "protein_atom_idx": [2]}


MIND = {("B", 1, ""): {"min_distance": 3.0}, ("B", 2, ""): {"min_distance": 3.9}, ("B", 3, ""): {"min_distance": 4.0},
        ("B", 4, ""): {"min_distance": 4.1}, ("B", 5, ""): {"min_distance": 3.2}, ("B", 6, ""): {"min_distance": 2.5}}
INTER = [inter("hydrogen_bond", 1), inter("vdw_contact", 2), inter("hydrophobic", 3),
         inter("hydrogen_bond", 4),                       # typed but outside the 4.0 A pocket
         inter("water_bridge", 5),                        # water-mediated only
         inter("unfavorable_contact", 6)]                 # never qualifies


def test_reference_rule():
    types = assemble.residue_types(INTER)
    r = assemble.reference_residues(MIND, types, QUAL, 4.0)
    assert r["reference"] == [("B", 1, ""), ("B", 2, ""), ("B", 3, "")]       # 4.0 A is inclusive
    assert r["typed_outside_direct"] == [("B", 4, "")]
    assert r["water_only"] == [("B", 5, "")]
    assert r["unfavorable"] == [("B", 6, "")]
    assert ("B", 5, "") in r["direct_without_typed"] and ("B", 6, "") in r["direct_without_typed"]
    assert r["vdw_only"] == [("B", 2, "")]


def test_water_bridge_plus_typed_interaction_qualifies():
    types = assemble.residue_types(INTER + [inter("hydrogen_bond", 5)])
    r = assemble.reference_residues(MIND, types, QUAL, 4.0)
    assert ("B", 5, "") in r["reference"] and r["water_only"] == []


def test_sources_attached_to_every_atom():
    atoms = [{"sidx": 1, "src_chain": "A", "src_auth_seq_id": 703, "src_icode": "", "src_resname": "LIG",
              "src_atom": "C1", "origin": "source", "match": "coordinates"},
             {"sidx": 2, "src_chain": "B", "src_auth_seq_id": 483, "src_icode": "", "src_resname": "HIS",
              "src_atom": "NE2", "origin": "built_by_prime", "match": "name"}]
    out = assemble.annotate_sources([inter("hydrogen_bond", 483)], atoms)[0]
    assert out["ligand_atom_source"][0]["src_atom"] == "C1"
    assert out["protein_atom_source"][0]["origin"] == "built_by_prime"


def test_key_rows_keep_only_specific_interactions():
    from protease_pockets.pocket import outputs

    hb = inter("hydrogen_bond", 1)
    hb.update(ligand_atom="N5", protein_atom="HD2", protein_residue_name="ASP", distance_angstrom=1.6,
              geometry_information={"h_acceptor_distance": 1.6, "donor_angle_D-H...A": 158.0, "ligand_role": "acceptor"})
    pp = inter("pi_pi", 2)
    pp.update(ligand_atom="C1;C2", protein_atom="CG;CZ", protein_residue_name="PHE", distance_angstrom=5.1,
              geometry_information={"geometry": "edge_to_face", "ring_plane_angle_deg": 80.0})
    vdw = inter("vdw_contact", 3)
    vdw.update(ligand_atom="C3", protein_atom="CB", protein_residue_name="ALA", distance_angstrom=3.8, geometry_information={})
    rows = outputs.key_rows({"interactions": [vdw, pp, hb], "chymo_of": {1: 189}})
    assert [r["interaction_type"] for r in rows] == ["hydrogen_bond", "pi_pi"]
    assert rows[0]["chymotrypsin_number"] == 189 and rows[0]["distance_kind"] == "H...acceptor"
    assert rows[1]["distance_kind"] == "centroid-centroid" and rows[1]["ligand_role"] == "edge_to_face"
