"""Combine geometry, Schrödinger interactions and chymotrypsin numbering into the Phase 4 pocket definitions.

No Schrödinger import: the interaction result is the JSON of ``schrodinger.pocket_interactions``.
Rules (D39/D40): the **reference pocket** = residues with >= 1 qualifying interaction type AND a heavy atom within the
direct-contact cutoff; water-mediated and unfavourable contacts never qualify.
"""

from __future__ import annotations

from collections import defaultdict
from typing import Any

from . import chymo_numbering, geometry
from .geometry import ResKey

SRC_FIELDS = ("src_chain", "src_auth_seq_id", "src_icode", "src_resname", "src_atom", "origin", "match")


def rid(k: ResKey) -> str:
    return f"{k[0]}:{k[1]}:{k[2]}"


def annotate_sources(interactions: list[dict[str, Any]], atoms: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Attach the source-mmCIF identity (atom_map, D35) of every ligand/protein atom of each interaction."""
    by_idx = {a["sidx"]: a for a in atoms}
    out = []
    for r in interactions:
        r = dict(r)
        for side, key in (("ligand", "ligand_atom_idx"), ("protein", "protein_atom_idx")):
            src = []
            for i in r[key]:
                a = by_idx[i]
                src.append({"prepared_idx": i, **{f: a.get(f) for f in SRC_FIELDS}})
            r[f"{side}_atom_source"] = src
        out.append(r)
    return out


def interaction_residue(r: dict[str, Any]) -> ResKey:
    return (r["protein_chain"], int(r["protein_residue_number"]), r.get("protein_icode") or "")


def residue_types(interactions: list[dict[str, Any]]) -> dict[ResKey, dict[str, int]]:
    out: dict[ResKey, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for r in interactions:
        out[interaction_residue(r)][r["interaction_type"]] += 1
    return {k: dict(v) for k, v in out.items()}


def reference_residues(mind: dict[ResKey, dict[str, Any]], types: dict[ResKey, dict[str, int]], qualifying: list[str],
                       direct_cutoff: float) -> dict[str, Any]:
    qual = set(qualifying)
    typed = {k for k, t in types.items() if qual & set(t)}
    direct = set(geometry.pocket(mind, direct_cutoff))
    ref = sorted(typed & direct)
    return {"reference": ref, "typed_outside_direct": sorted(typed - direct),
            "direct_without_typed": sorted(direct - typed),
            "vdw_only": sorted(k for k in ref if set(types[k]) & qual == {"vdw_contact"}),
            "water_only": sorted(k for k, t in types.items() if "water_bridge" in t and not (qual & set(t))),
            "unfavorable": sorted(k for k, t in types.items() if "unfavorable_contact" in t)}


def functional_pocket(cfg: dict[str, Any], mapping: dict[int, int], reference: list[ResKey], mind: dict[ResKey, dict],
                      extended: set[ResKey], residues: set[ResKey]) -> dict[str, Any]:
    """Curated functional pocket: reference residues + catalytic residues + subsite residues (mapped, never assumed)."""
    by_num = {k[1]: k for k in residues if k[2] == ""}
    members: dict[ResKey, set[str]] = defaultdict(set)
    for k in reference:
        members[k].add("interaction")
    unmapped, outside = [], []
    for site, positions in cfg["subsites"].items():
        for c in positions:
            t = mapping.get(c)
            k = by_num.get(t) if t else None
            if k is None:
                unmapped.append({"subsite": site, "chymotrypsin": c, "reason": "no aligned MASP-2 residue" if t is None
                                 else f"MASP-2 {t} not in the structure"})
                continue
            always = site in ("catalytic_triad", "oxyanion_hole")
            if cfg.get("require_inside_extended", True) and not always and k not in extended:
                outside.append({"subsite": site, "chymotrypsin": c, "residue": rid(k)})
                continue
            members[k].add(site)
    return {"members": {k: sorted(v) for k, v in sorted(members.items())}, "unmapped": unmapped,
            "outside_extended_pocket": outside}


def build(atoms: list[dict[str, Any]], result: dict[str, Any], cfg: dict[str, Any], mapping: dict[int, int]) -> dict[str, Any]:
    pc, fc = cfg["pockets"], cfg["functional"]
    mind = geometry.min_distances(atoms)
    inter = annotate_sources(result["interactions"], atoms)
    types = residue_types(inter)
    direct = geometry.pocket(mind, pc["direct_cutoff"])
    extended = geometry.pocket(mind, pc["extended_cutoff"])
    ref = reference_residues(mind, types, cfg["reference"]["qualifying_types"], pc["direct_cutoff"])
    func = functional_pocket(fc, mapping, ref["reference"], mind, set(extended), set(mind))
    return {"min_distance": mind, "interactions": inter, "types": types, "direct": direct, "extended": extended,
            "sensitivity": geometry.sensitivity(mind, pc["sensitivity_cutoffs"], pc["direct_cutoff"]),
            "reference": ref, "functional": func, "chymo_of": {t: c for c, t in mapping.items()}}


def label_of(k: ResKey, resname: str, chymo_of: dict[int, int]) -> str:
    return chymo_numbering.label(chymo_of.get(k[1]) if k[2] == "" else None, resname, k[1])
