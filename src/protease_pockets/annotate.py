"""Tier B structure-level annotation of one PDB entry (combines validation and ligand analysis)."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np

from .config import Target
from .ligand_metadata import annotate_ligands, classify_ligand, polypeptide_partners
from .mmcif_utils import StructureModel, parse_validation_xml
from .residues import ResidueId
from .structure_selection import is_additive
from .structure_validation import assess_unit, catalytic_cores, map_target_chains, pocket_quality, unit_members

log = logging.getLogger(__name__)

CLASS_RANK = {"small_molecule": 0, "covalent_small_molecule": 1, "polypeptide_inhibitor": 2, "fragment_like": 3}


def _sort_key(item: dict) -> tuple:
    rscc = item.get("rscc")
    return (CLASS_RANK.get(item["ligand_class"], 9), -(rscc if rscc is not None else 0.0),
            -(item.get("completeness") or 0.0), -(item.get("n_heavy") or 0), item["key"])


def annotate_entry(entry: dict, cif: Path, validation_xml: Path | None, resolved_target: dict, target: Target,
                   cfg) -> dict[str, Any]:
    elig, lig_cfg = cfg.eligibility, cfg.ligands
    model = StructureModel(cif)
    val_entry, val_res = ({}, None)
    if validation_xml and validation_xml.is_file():
        try:
            val_entry, val_res = parse_validation_xml(validation_xml)
        except Exception as exc:  # noqa: BLE001
            log.warning("%s: cannot parse validation XML (%s)", entry["pdb_id"], exc)

    ents = {e["accession"]: e for e in resolved_target["entities"]}
    salt_bridge_check = target.activation_salt_bridge_check
    maps = map_target_chains(model, entry["polymers"], ents)
    chains: list = []
    for core in catalytic_cores(maps, ents):
        rent = ents[core.accession]
        excluded = {iso: rent["isoform_sequences"][iso] for iso in target.exclude_isoforms
                    if iso in rent.get("isoform_sequences", {})}
        members = unit_members(model, core, maps, rent)
        chains.append(assess_unit(model, members, rent, excluded, elig, salt_bridge_check))

    catalytic = {}
    for ca in chains:
        if ca.triad.get("ser") and ca.triad.get("his"):
            catalytic[ca.chain] = {"ser": ResidueId.parse(ca.triad["ser"]["residue"]),
                                   "his": ResidueId.parse(ca.triad["his"]["residue"])}
    exclude = set(lig_cfg.additives) | set(lig_cfg.amino_acid_components)
    ligands = annotate_ligands(model, entry, catalytic, lig_cfg, exclude) if catalytic else []
    for lg in ligands:
        classify_ligand(lg, entry, lig_cfg)
    partners = polypeptide_partners(model, entry, catalytic, lig_cfg.polypeptide_active_site_distance_A)

    # Candidate binders in the active site
    binders: list[dict] = []
    for lg in ligands:
        if lg.in_active_site:
            binders.append({"key": lg.key, "kind": "ligand", "ligand_class": lg.ligand_class, "rscc": lg.rscc,
                            "completeness": lg.completeness, "n_heavy": lg.n_heavy_modelled,
                            "catalytic_chain": lg.catalytic_chain})
    for pp in partners:
        if pp.in_active_site:
            binders.append({"key": f"{pp.chain}:polypeptide", "kind": "polypeptide",
                            "ligand_class": "polypeptide_inhibitor", "rscc": None, "completeness": None,
                            "n_heavy": pp.length, "catalytic_chain": pp.catalytic_chain})
    binders.sort(key=_sort_key)
    primary = binders[0] if binders else None

    pocket = None
    primary_chain = None
    if primary:
        primary_chain = next((c for c in chains if c.chain == primary["catalytic_chain"]), None)
        if primary["kind"] == "ligand":
            lg = next(l for l in ligands if l.key == primary["key"])
            rids = [ResidueId.parse(r) for r in lg.residues]
            coords = model.coords_of(rids)
            excl = set(rids)
        else:
            chain = primary["key"].split(":")[0]
            cat = catalytic[primary["catalytic_chain"]]
            og = model.get(cat["ser"]).atom("OG").xyz
            recs = [r for r in model.chain_residues(chain) if len(r.coords())
                    and float(np.min(np.linalg.norm(r.coords() - og, axis=1))) <= 8.0]
            coords = model.coords_of([r.rid for r in recs])
            excl = {r.rid for r in model.chain_residues(chain)}
        pocket = pocket_quality(model, coords, elig.pocket_radius_A, val_res,
                                primary_chain.mutations if primary_chain else [], excl)
    elif chains:
        primary_chain = chains[0]

    return {
        "pdb_id": entry["pdb_id"],
        "file": str(cif.name),
        "validation_entry": {k: val_entry.get(k) for k in ("PDB-Rfree", "DCC_Rfree", "clashscore",
                                                           "percent-RSRZ-outliers", "PDB-resolution",
                                                           "EMDB-resolution", "Q_score") if k in val_entry},
        "chains": [c.to_dict() for c in chains],
        "primary_chain": primary_chain.chain if primary_chain else None,
        "ligands": [l.to_dict() for l in ligands],
        "polypeptide_partners": [p.to_dict() for p in partners],
        "active_site_binders": binders,
        "primary_binder": primary,
        "pocket": pocket,
        "additives_present": sorted({r.name for r in model.nonpolymer_residues() if is_additive(r.name, lig_cfg)}),
    }
