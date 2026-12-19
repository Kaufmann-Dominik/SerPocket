import pytest

from protease_pockets.config import Settings
from protease_pockets.ligand_metadata import (annotate_ligands, classify_ligand, group_ligands,
                                              polypeptide_partners, stereo_check)
from protease_pockets.mmcif_utils import StructureModel
from protease_pockets.residues import ResidueId


@pytest.fixture(scope="module")
def model(fixtures):
    return StructureModel(fixtures / "thrombin_1ppb_site.cif")


@pytest.fixture(scope="module")
def lig_cfg(settings):
    return settings.selection.ligands


CAT = {"H": {"ser": ResidueId("H", 195), "his": ResidueId("H", 57)}}
ENTRY = {"title": "thrombin with PPACK", "keywords": "hydrolase", "deposit_groups": [],
         "nonpolymers": [{"comp_id": "0G6", "heavy_atoms": 30, "inchikey": None, "smiles": None,
                          "instances": [{"auth_chain": "H", "auth_seq_id": "1", "val_RSCC": 0.96}]}],
         "polymers": [{"entity_id": "1", "is_target": False, "polymer_type": "Protein", "description": "light chain",
                       "length": 36, "uniprot": []}]}


def test_additives_excluded_and_grouping(model, lig_cfg):
    groups = group_ligands(model, set(lig_cfg.additives))
    assert [[r.name for r in g] for g in groups] == [["0G6"]]
    assert group_ligands(model, set(lig_cfg.additives) | {"0G6"}) == []


def test_covalent_active_site_ligand(model, lig_cfg):
    (lg,) = annotate_ligands(model, ENTRY, CAT, lig_cfg, set(lig_cfg.additives))
    assert lg.covalent and {l["protein_residue"] for l in lg.covalent_links} == {"H:195", "H:57"}
    assert lg.in_active_site and lg.min_dist_ser_og < 2.0
    assert lg.completeness == 1.0 and lg.rscc == 0.96
    classify_ligand(lg, ENTRY, lig_cfg)
    assert lg.ligand_class == "covalent_small_molecule"


def test_fragment_keyword_and_size(model, lig_cfg):
    (lg,) = annotate_ligands(model, ENTRY, CAT, lig_cfg, set(lig_cfg.additives))
    classify_ligand(lg, {**ENTRY, "title": "PanDDA analysis group deposition"}, lig_cfg)
    assert lg.ligand_class == "fragment_like"
    (lg2,) = annotate_ligands(model, ENTRY, CAT, lig_cfg, set(lig_cfg.additives))
    lg2.n_heavy_expected = 9
    classify_ligand(lg2, ENTRY, lig_cfg)
    assert lg2.ligand_class == "fragment_like"


def test_distant_partner_is_not_active_site_inhibitor(model, lig_cfg):
    # Chain L (light chain) is used here as a stand-in for an exosite-bound peptide such as hirudin.
    (pp,) = polypeptide_partners(model, ENTRY, CAT, lig_cfg.polypeptide_active_site_distance_A)
    assert pp.chain == "L" and not pp.in_active_site and pp.min_dist_ser_og > 4.0


def test_stereo_check_not_checked_paths(model):
    lig = [r for r in model.nonpolymer_residues() if r.name == "0G6"]
    assert stereo_check(lig, None, None)["status"] == "not_checked"
    assert stereo_check(lig + lig, "C", "X")["reason"] == "multi-component ligand"


def test_stereo_check_detects_identity_and_enantiomer():
    """Independent geometric check: build (R)-1-phenylethanol, then compare against R and S templates."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from protease_pockets.mmcif_utils import AtomRec, ResidueRec
    import numpy as np

    mol = Chem.AddHs(Chem.MolFromSmiles("C[C@@H](O)c1ccccc1"))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    conf = mol.GetConformer()
    rec = ResidueRec(ResidueId("A", 1), "LIG", None, "B", "2", True)
    for i, a in enumerate(mol.GetAtoms()):
        if a.GetAtomicNum() == 1:
            continue
        p = conf.GetAtomPosition(i)
        rec.atoms.append(AtomRec(f"{a.GetSymbol()}{i}", a.GetSymbol().upper(), "", 1.0, 10.0, np.array([p.x, p.y, p.z])))
    key_r = Chem.MolToInchiKey(Chem.MolFromSmiles("C[C@@H](O)c1ccccc1"))
    key_s = Chem.MolToInchiKey(Chem.MolFromSmiles("C[C@H](O)c1ccccc1"))
    assert stereo_check([rec], "C[C@@H](O)c1ccccc1", key_r)["status"] == "identical"
    assert stereo_check([rec], "C[C@H](O)c1ccccc1", key_s)["status"] == "stereo_or_protonation_differs"
