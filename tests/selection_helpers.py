"""Synthetic annotation/evidence records for selection and reporting tests."""

from protease_pockets.config import Entity, Target


def target(entities=("P1",), pending=False):
    ents = [Entity(accession=a, isoform=f"{a}-1", species="Homo sapiens", role="primary" if i == 0 else "alternative")
            for i, a in enumerate(entities)]
    return Target(id="TGT", name="Test protease", active_form="active", entities=ents,
                  entity_decision="pending_review" if pending else "fixed")


def resolved(entities=("P1",)):
    return {"entities": [{"accession": a, "organism": "Homo sapiens", "role": "primary", "species_exception": False}
                         for a in entities]}


def annotation(pdb, acc="P1", ligand_class="small_molecule", rscc=0.95, issues=(), covalent=False, kind="ligand",
               inchikey=None, comp="LIG", heavy=30):
    key = f"A:{comp}:1" if kind == "ligand" else "B:polypeptide"
    chain = {"chain": "A", "accession": acc, "issues": list(issues), "flags": [], "member_chains": ["A"],
             "sp_identity": 1.0, "sp_coverage": 1.0, "mutations": [],
             "triad": {"his": {"residue": "A:57"}, "asp": {"residue": "A:102"}, "ser": {"residue": "A:195"},
                       "his_ne2_ser_og": 2.9, "his_nd1_asp_od": 2.7, "geometry_ok": True, "notes": []},
             "activation": {"state": "active", "evidence": ["Ile16–Asp194 salt bridge 2.8 Å"]}}
    lig = {"key": key, "ligand_class": ligand_class, "rscc": rscc, "completeness": 1.0, "mean_occupancy": 1.0,
           "covalent": covalent, "covalent_links": [], "n_heavy_modelled": heavy, "n_heavy_expected": heavy,
           "altlocs": [], "rsr": 0.1, "q_score": None, "min_dist_ser_og": 3.2, "residues": ["A:1"],
           "stereo_check": {"status": "identical"}, "class_reasons": [],
           "ccd": {"comp_id": comp, "name": "ligand", "inchikey": inchikey or f"{pdb}KEY-AAAA-N", "formula": "C",
                   "formula_weight": 400.0, "smiles_stereo": "C"}}
    binder = {"key": key, "kind": kind, "ligand_class": ligand_class, "rscc": rscc, "completeness": 1.0,
              "n_heavy": heavy, "catalytic_chain": "A"}
    return {"pdb_id": pdb, "chains": [chain], "primary_chain": "A", "ligands": [lig] if kind == "ligand" else [],
            "polypeptide_partners": [] if kind == "ligand" else
            [{"chain": "B", "description": "peptide", "length": 14, "min_dist_ser_og": 2.8,
              "closest_residue": "B:5 LYS", "in_active_site": True}],
            "active_site_binders": [binder], "primary_binder": binder,
            "pocket": {"n_residues": 25, "completeness": 1.0, "missing_segments_near": [], "altloc_residues": [],
                       "rsrz_outliers": [], "rsrz_known": 25, "engineered_mutations": []}}


def candidate(pdb, res=1.8, rfree=0.2, clash=3.0, acc="P1", method="X-ray"):
    return {"pdb_id": pdb, "resolution": res, "rfree": rfree, "clashscore": clash, "method": method, "methods": [],
            "title": f"structure {pdb}", "citation": {"doi": "10.1/x", "pmid": 1, "title": "t", "journal": "J",
                                                      "year": 2020}, "release_date": "2020-01-01", "revision": "1.0",
            "percent_rsrz_outliers": 1.0, "polymers": [{"is_target": True, "uniprot": [acc]}]}


def evidence(entries):
    """entries: {pdb: (affinity_class, drug_status)}"""
    ligs = {}
    for pdb, (aff, drug) in entries.items():
        ligs[f"{pdb}KEY-AAAA-N"] = {"inchikey": f"{pdb}KEY-AAAA-N", "comp_ids": ["LIG"], "pdb_ids": [pdb],
                                    "name": "ligand", "affinity_class": aff, "affinity_summary": None,
                                    "affinities": [], "drug": {"status": drug, "evidence": [], "flags": []}}
    return {"ligands": ligs, "polypeptides": {}}
