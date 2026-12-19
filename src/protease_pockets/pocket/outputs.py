"""Writers for the Phase 4 outputs (Spec 4.5): CSV/YAML/JSON tables and the pocket structure."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import yaml

from ..prep import export_files
from . import assemble
from .assemble import rid
from .geometry import ResKey, res_key

TYPE_ORDER = ["hydrogen_bond", "aromatic_hydrogen_bond", "halogen_bond", "salt_bridge", "pi_pi", "cation_pi",
              "hydrophobic", "vdw_contact", "water_bridge", "unfavorable_contact"]


def _write_csv(path: Path, header: list[str], rows: list[list[Any]]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def _flags(built: dict[str, Any], cfg: dict[str, Any]) -> dict[ResKey, dict[str, Any]]:
    mind = built["min_distance"]
    ref = set(built["reference"]["reference"])
    func = built["functional"]["members"]
    sens = built["sensitivity"]
    cuts = sens["cutoffs"]
    out = {}
    for k in built["extended"]:
        d = mind[k]["min_distance"]
        out[k] = {"in_cutoffs": {c: d <= c for c in cuts}, "reference": k in ref, "functional": func.get(k, []),
                  "types": built["types"].get(k, {})}
    return out


def residues_csv(path: Path, built: dict[str, Any], cfg: dict[str, Any]) -> None:
    mind, chy = built["min_distance"], built["chymo_of"]
    fl = _flags(built, cfg)
    cuts = built["sensitivity"]["cutoffs"]
    direct = set(built["direct"])
    water_only = set(built["reference"]["water_only"])
    hdr = (["chain", "resnum", "icode", "resname", "chymotrypsin_number", "label", "min_heavy_atom_distance",
            "closest_protein_atom", "closest_ligand_atom", "in_direct_pocket", "in_extended_pocket"]
           + [f"within_{c}" for c in cuts]
           + ["is_reference_pocket", "functional_roles", "interaction_types", "water_mediated_only"])
    rows = []
    for k in built["extended"]:
        m, f = mind[k], fl[k]
        rows.append([k[0], k[1], k[2], m["resname"], chy.get(k[1], "") if k[2] == "" else "",
                     assemble.label_of(k, m["resname"], chy), round(m["min_distance"], 3), m["protein_atom"],
                     m["ligand_atom"], k in direct, True] + [f["in_cutoffs"][c] for c in cuts]
                    + [f["reference"], ";".join(f["functional"]),
                       ";".join(t for t in TYPE_ORDER if t in f["types"]), k in water_only])
    _write_csv(path, hdr, rows)


def atoms_csv(path: Path, atoms: list[dict[str, Any]], built: dict[str, Any]) -> list[dict[str, Any]]:
    """Atoms of the extended pocket residues + ligand; returns the rows (also used for the structure file)."""
    ext, mind = set(built["extended"]), built["min_distance"]
    lig = [a for a in atoms if a["role"] == "ligand" and a["element"].upper() not in ("H", "D")]
    import numpy as np

    lx = np.array([[a["x"], a["y"], a["z"]] for a in lig])
    sel = [a for a in atoms if a["role"] == "protein" and res_key(a) in ext]
    hdr = ["prepared_idx", "chain", "resnum", "icode", "resname", "atom", "element", "x", "y", "z", "min_distance_to_ligand_heavy",
           "origin", "src_chain", "src_auth_seq_id", "src_icode", "src_resname", "src_atom"]
    rows = []
    for a in sel:
        d = float(np.linalg.norm(lx - np.array([a["x"], a["y"], a["z"]]), axis=1).min())
        rows.append([a["sidx"], a["chain"], a["resnum"], a["icode"], a["resname"], a["name"], a["element"], a["x"],
                     a["y"], a["z"], round(d, 3), a["origin"], a["src_chain"], a["src_auth_seq_id"], a["src_icode"],
                     a["src_resname"], a["src_atom"]])
    _write_csv(path, hdr, rows)
    return sel


def fingerprint_csv(path: Path, built: dict[str, Any], sift: dict[str, Any] | None) -> None:
    sift_by_res = {}
    if sift:
        for r in sift["rows"]:
            ch, num, ic = r["residue_id"].split(":")
            sift_by_res[(ch, int(num), ic.strip())] = r["bits"]
    hdr = ["chain", "resnum", "icode", "resname"] + TYPE_ORDER + ["n_interactions", "sift_bits"]
    rows = []
    for k in built["extended"]:
        t = built["types"].get(k, {})
        rows.append([k[0], k[1], k[2], built["min_distance"][k]["resname"]] + [t.get(x, 0) for x in TYPE_ORDER]
                    + [sum(t.values()), sift_by_res.get(k, "")])
    _write_csv(path, hdr, rows)


def reference_yaml(path: Path, built: dict[str, Any], cfg: dict[str, Any], meta: dict[str, Any]) -> dict[str, Any]:
    mind, chy, types = built["min_distance"], built["chymo_of"], built["types"]
    qual = set(cfg["reference"]["qualifying_types"])
    ref = built["reference"]
    residues = [{"id": rid(k), "chain": k[0], "resnum": k[1], "icode": k[2], "resname": mind[k]["resname"],
                 "chymotrypsin_number": chy.get(k[1]) if k[2] == "" else None,
                 "min_heavy_atom_distance": round(mind[k]["min_distance"], 3),
                 "interaction_types": sorted(qual & set(types[k]))} for k in ref["reference"]]
    doc = {"frozen": True, "purpose": "Phase 5 reference selection (Spec 5.2): MASP-2 residues that interact with the "
                                      "co-crystallised inhibitor. No other residue may be added.",
           "target": cfg["target"], "ligand": meta["ligand"], "source_structure": meta["source_structure"],
           "numbering": "UniProt (D22); residue id = chain:resnum:icode",
           "criteria": {"rule": "residue has >= 1 qualifying interaction type AND a heavy atom within direct_cutoff of a "
                                "ligand heavy atom (D39); water-mediated and unfavourable contacts do not qualify (D40)",
                        "qualifying_types": sorted(qual), "direct_cutoff": cfg["pockets"]["direct_cutoff"],
                        "interaction_parameters": cfg["interactions"], "hbond_api_arguments": meta["hbond_api_arguments"]},
           "n_residues": len(residues), "reference_residue_ids": [r["id"] for r in residues], "residues": residues,
           "not_included": {"typed_outside_direct_pocket": [rid(k) for k in ref["typed_outside_direct"]],
                            "water_mediated_only": [rid(k) for k in ref["water_only"]],
                            "direct_contact_without_typed_interaction": [rid(k) for k in ref["direct_without_typed"]]},
           "notes": {"vdw_only_residues": [rid(k) for k in ref["vdw_only"]]},
           "other_pockets": {"direct_contact": [rid(k) for k in built["direct"]],
                             "extended": [rid(k) for k in built["extended"]],
                             "functional_curated_not_for_phase5": {rid(k): v for k, v in built["functional"]["members"].items()},
                             "sensitivity_core": [rid(k) for k in built["sensitivity"]["core"]]},
           "provenance": meta["provenance"]}
    path.write_text("# Frozen MASP-2 reference pocket for Phase 5. Generated by `protease-pockets pocket`; do not edit by hand.\n"
                    + yaml.safe_dump(doc, sort_keys=False, default_flow_style=False))
    return doc


def pocket_structure(outdir: Path, atoms: list[dict[str, Any]], built: dict[str, Any], name: str) -> dict[str, Any]:
    """Extended pocket residues + ligand + the waters of water bridges, residue-contiguous, as mmCIF; round-trip checked."""
    ext = set(built["extended"])
    bridge_waters = {(r["geometry_information"]["water_atom_idx"]) for r in built["interactions"]
                     if r["interaction_type"] == "water_bridge"}
    water_res = {res_key(a) for a in atoms if a["sidx"] in bridge_waters}
    rows = [a for a in atoms if a["role"] == "ligand" or (a["role"] == "protein" and res_key(a) in ext)
            or (a["role"] == "water" and res_key(a) in water_res)]
    cif, pdb = outdir / "pocket_structure.cif", outdir / "pocket_structure.pdb"
    export_files.build_structure(rows, name).make_mmcif_document().write_file(str(cif))
    alias = export_files.pdb_aliases(rows)          # PDB residue names have 3 characters (e.g. A1A1Z -> A1A)
    prows = [{**r, "resname": alias.get(r["resname"], r["resname"])} for r in rows]
    export_files.build_structure(prows, name).write_pdb(str(pdb))
    res = {"mmcif": export_files.round_trip(rows, cif, "mmcif"), "pdb": export_files.round_trip(prows, pdb, "pdb"),
           "pdb_residue_name_aliases": alias, "n_atoms": len(rows), "n_bridge_waters": len(water_res)}
    bad = [f for f in ("mmcif", "pdb") if not res[f]["faithful_coordinates"]]
    if bad:
        raise RuntimeError(f"pocket structure round trip failed for {bad}: {[res[f]['reasons'] for f in bad]}")
    return res


KEY_TYPES = ["hydrogen_bond", "salt_bridge", "aromatic_hydrogen_bond", "halogen_bond", "pi_pi", "cation_pi"]


def key_rows(built: dict[str, Any]) -> list[dict[str, Any]]:
    """Specific interactions (H-bonds, salt bridges, aromatic H-bonds, halogen bonds, pi-pi, cation-pi), one row each."""
    chy, rows = built["chymo_of"], []
    for r in built["interactions"]:
        if r["interaction_type"] not in KEY_TYPES:
            continue
        g = r["geometry_information"]
        k = (r["protein_chain"], int(r["protein_residue_number"]), r.get("protein_icode") or "")
        rows.append({"chain": k[0], "resnum": k[1], "icode": k[2], "resname": r["protein_residue_name"],
                     "chymotrypsin_number": chy.get(k[1], "") if k[2] == "" else "",
                     "interaction_type": r["interaction_type"],
                     "ligand_role": g.get("ligand_role", g.get("geometry", "")),
                     "protein_atom": r["protein_atom"], "ligand_atom": r["ligand_atom"],
                     "distance_angstrom": r["distance_angstrom"],
                     "distance_kind": "centroid-centroid" if r["interaction_type"] in ("pi_pi", "cation_pi")
                     else ("H...acceptor" if "h_acceptor_distance" in g else "atom-atom"),
                     "donor_angle_deg": g.get("donor_angle_D-H...A", ""), "acceptor_angle_deg": g.get("acceptor_angle_H...A-X", ""),
                     "donor_acceptor_distance": g.get("donor_acceptor_distance", ""),
                     "ring_plane_angle_deg": g.get("ring_plane_angle_deg", "")})
    order = {t: i for i, t in enumerate(KEY_TYPES)}
    return sorted(rows, key=lambda x: (order[x["interaction_type"]], x["chain"], x["resnum"], x["protein_atom"]))


def key_interactions_csv(path: Path, built: dict[str, Any]) -> list[dict[str, Any]]:
    rows = key_rows(built)
    hdr = ["chain", "resnum", "icode", "resname", "chymotrypsin_number", "interaction_type", "ligand_role", "protein_atom",
           "ligand_atom", "distance_angstrom", "distance_kind", "donor_angle_deg", "acceptor_angle_deg",
           "donor_acceptor_distance", "ring_plane_angle_deg"]
    _write_csv(path, hdr, [[r[h] for h in hdr] for r in rows])
    return rows


def interactions_json(path: Path, built: dict[str, Any], result: dict[str, Any], meta: dict[str, Any]) -> None:
    doc = {"ligand": meta["ligand"], "schrodinger_release": result["schrodinger_release"],
           "hbond_api_arguments": result["hbond_api_arguments"], "parameters": meta["parameters"],
           "n_interactions": len(built["interactions"]), "sift_error": result.get("sift_error"),
           "interactions": built["interactions"]}
    path.write_text(json.dumps(doc, indent=1, default=str))

