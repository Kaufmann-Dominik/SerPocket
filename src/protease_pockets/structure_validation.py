"""Structure-level validation of candidate entries (Phase 1, Tier B).

Checks, per catalytic chain:

- identity: entity maps to the target accession; catalytic-domain identity to the intended isoform
  (rejects e.g. MASP-3 entries that share the MASP-1 accession); coverage of the Peptidase S1 domain
- catalytic triad: residues present and geometrically consistent; triad mutations (e.g. S195A)
- activation state: precursor peptide bond and Ile16–Asp194 salt bridge (configurable per target)
- engineered mutations relative to UniProt
- local pocket quality around a ligand (completeness, missing residues, altlocs, RSRZ, mutations)
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np

from .mmcif_utils import StructureModel, ValidationResidue, atom_distance, min_distance, side_chain_complete
from .residue_mapping import align_sequences, best_mapping
from .residues import ResidueId

THREE_TO_ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
                "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
                "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


@dataclass
class ChainAssessment:
    chain: str
    entity_id: str
    accession: str
    mapping_source: str
    sp_identity: float
    sp_coverage: float
    excluded_isoform_identity: dict[str, float]
    triad: dict[str, Any]
    activation: dict[str, Any]
    mutations: list[dict[str, Any]]
    observed_sp_fraction: float
    issues: list[str] = field(default_factory=list)
    flags: list[str] = field(default_factory=list)
    member_chains: list[str] = field(default_factory=list)

    @property
    def unp_to_res(self) -> dict[int, ResidueId]:
        return {int(k): ResidueId.parse(v) for k, v in self.triad.get("_unp_to_res", {}).items()}

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["triad"] = {k: v for k, v in self.triad.items() if not k.startswith("_")}
        return d


# --------------------------------------------------------------------------- mapping


def map_chain(model: StructureModel, chain: str, polymer: dict, accession: str,
              uniprot_seq: str) -> tuple[dict[int, ResidueId], dict[int, int], dict]:
    """Return (UniProt pos → ResidueId, label_seq → UniProt pos, provenance)."""
    regions = None
    for aln in polymer.get("uniprot_alignments", []):
        if aln.get("accession") == accession:
            regions = [tuple(r) for r in aln["regions"]]
            break
    label_to_unp, info = best_mapping(polymer["sequence"], uniprot_seq, regions)
    label_to_auth = model.label_to_auth(chain, polymer["entity_id"])
    unp_to_res = {}
    for label, unp in label_to_unp.items():
        rid = label_to_auth.get(label)
        if rid is not None:
            unp_to_res[unp] = rid
    return unp_to_res, label_to_unp, info


def find_mutations(polymer_seq: str, label_to_unp: dict[int, int], uniprot_seq: str,
                   label_to_auth: dict[int, ResidueId]) -> list[dict[str, Any]]:
    out = []
    for label, unp in sorted(label_to_unp.items()):
        if not (0 < label <= len(polymer_seq) and 0 < unp <= len(uniprot_seq)):
            continue
        obs, wt = polymer_seq[label - 1], uniprot_seq[unp - 1]
        if obs != wt:
            rid = label_to_auth.get(label)
            out.append({"uniprot_pos": unp, "wild_type": wt, "observed": obs, "label_seq": label,
                        "residue": str(rid) if rid else None})
    return out


# --------------------------------------------------------------------------- triad


def assess_triad(model: StructureModel, unp_to_res: dict[int, ResidueId], resolved: dict,
                 his_ser_max: float, his_asp_max: float) -> dict[str, Any]:
    cands = resolved["triad_candidates"]
    out: dict[str, Any] = {"his": None, "asp": None, "ser": None, "complete": False, "geometry_ok": False,
                           "mutated": [], "his_ne2_ser_og": None, "his_nd1_asp_od": None, "notes": []}

    def _res(pos: int):
        rid = unp_to_res.get(pos)
        return (rid, model.get(rid)) if rid else (None, None)

    expected = {"H": "HIS", "D": "ASP", "S": "SER"}
    chosen: dict[str, tuple] = {}
    for code in ("H", "S"):
        for pos in cands.get(code, []):
            rid, rec = _res(pos)
            if rec is None:
                continue
            if rec.name != expected[code]:
                out["mutated"].append({"uniprot_pos": pos, "expected": expected[code], "observed": rec.name,
                                       "residue": str(rid)})
            chosen[code] = (pos, rid, rec)
            break
    his = chosen.get("H", (None, None, None))[2]
    ser = chosen.get("S", (None, None, None))[2]
    out["his_ne2_ser_og"] = atom_distance(his, "NE2", ser, ["OG"])

    # Asp: pick the candidate whose carboxylate is closest to His ND1 (resolves UniProt ambiguity)
    best = None
    for pos in cands.get("D", []):
        rid, rec = _res(pos)
        if rec is None:
            continue
        d = atom_distance(his, "ND1", rec, ["OD1", "OD2"])
        if rec.name != "ASP":
            out["mutated"].append({"uniprot_pos": pos, "expected": "ASP", "observed": rec.name, "residue": str(rid)})
        if best is None or (d is not None and (best[3] is None or d < best[3])):
            best = (pos, rid, rec, d)
    if best:
        chosen["D"] = best[:3]
        out["his_nd1_asp_od"] = best[3]
        if len(cands.get("D", [])) > 1:
            out["notes"].append(f"Asp chosen geometrically among UniProt candidates {cands['D']}: {best[0]}")

    for code, key in (("H", "his"), ("D", "asp"), ("S", "ser")):
        if code in chosen:
            pos, rid, rec = chosen[code][:3]
            out[key] = {"uniprot_pos": pos, "residue": str(rid), "name": rec.name}
    out["complete"] = all(out[k] for k in ("his", "asp", "ser")) and not out["mutated"]
    out["geometry_ok"] = bool(
        out["complete"] and out["his_ne2_ser_og"] is not None and out["his_ne2_ser_og"] <= his_ser_max
        and out["his_nd1_asp_od"] is not None and out["his_nd1_asp_od"] <= his_asp_max)
    if out["complete"] and not out["geometry_ok"]:
        out["notes"].append("triad residues present but outside the hydrogen-bond geometry limits")
    out["_unp_to_res"] = {str(k): str(v) for k, v in unp_to_res.items()}
    return out


# --------------------------------------------------------------------------- activation


def assess_activation(model: StructureModel, unp_to_res: dict[int, ResidueId], label_to_unp: dict[int, int],
                      resolved: dict, salt_bridge_check: bool, salt_bridge_max: float,
                      peptide_bond_max: float) -> dict[str, Any]:
    """Classify the activation state of the catalytic chain.

    - ``zymogen``: the precursor residue is observed and peptide-bonded to the mature N-terminus, or the
      precursor segment is part of the construct and there is no salt-bridge evidence of activation.
    - ``active``: Ile16–Asp194 salt bridge observed (or, for targets without that check, the precursor
      segment is absent from the construct).
    - ``uncertain``: precursor absent from the construct but no salt bridge observed (e.g. disordered N-terminus).
    """
    start = resolved.get("mature_start")
    asp194 = resolved.get("asp194")
    out: dict[str, Any] = {"state": "uncertain", "mature_start_residue": None, "precursor_in_construct": None,
                           "peptide_bond_distance": None, "salt_bridge_distance": None, "evidence": []}
    if not start:
        out["evidence"].append("no mature chain start in UniProt")
        return out
    in_construct = (start - 1) in set(label_to_unp.values())
    out["precursor_in_construct"] = in_construct
    rid16 = unp_to_res.get(start)
    rec16 = model.get(rid16) if rid16 else None
    out["mature_start_residue"] = f"{rid16} {rec16.name}" if rec16 else None
    prev = unp_to_res.get(start - 1)
    rec_prev = model.get(prev) if prev else None
    if rec_prev is not None and rec16 is not None:
        out["peptide_bond_distance"] = atom_distance(rec_prev, "C", rec16, ["N"])
    if asp194 and rec16 is not None:
        rid194 = unp_to_res.get(asp194)
        rec194 = model.get(rid194) if rid194 else None
        out["salt_bridge_distance"] = atom_distance(rec16, "N", rec194, ["OD1", "OD2"])

    bonded = out["peptide_bond_distance"] is not None and out["peptide_bond_distance"] <= peptide_bond_max
    bridge = out["salt_bridge_distance"] is not None and out["salt_bridge_distance"] <= salt_bridge_max
    if bonded:
        out["state"] = "zymogen"
        out["evidence"].append(f"precursor residue peptide-bonded to mature N-terminus "
                               f"(C–N {out['peptide_bond_distance']:.2f} Å)")
    elif salt_bridge_check and bridge:
        out["state"] = "active"
        out["evidence"].append(f"Ile16–Asp194 salt bridge {out['salt_bridge_distance']:.2f} Å")
    elif not salt_bridge_check:
        out["state"] = "zymogen" if in_construct else "active"
        out["evidence"].append("precursor segment " + ("present in" if in_construct else "absent from")
                               + " the construct (salt-bridge check disabled for this target)")
    elif in_construct:
        out["state"] = "zymogen"
        out["evidence"].append("precursor segment in the construct and no Ile16–Asp194 salt bridge observed")
    else:
        out["evidence"].append("mature N-terminus free but Ile16–Asp194 salt bridge not observed")
    return out


# --------------------------------------------------------------------------- catalytic units


@dataclass
class ChainMap:
    chain: str
    polymer: dict
    accession: str
    unp_to_res: dict[int, ResidueId]
    label_to_unp: dict[int, int]
    info: dict


def map_target_chains(model: StructureModel, polymers: list[dict], resolved_by_acc: dict[str, dict]) -> list[ChainMap]:
    out = []
    for poly in polymers:
        if not poly.get("is_target"):
            continue
        acc = next((a for a in poly["uniprot"] if a in resolved_by_acc), None)
        if not acc:
            continue
        for chain in model.polymer_chains(poly["entity_id"]):
            unp_to_res, label_to_unp, info = map_chain(model, chain, poly, acc, resolved_by_acc[acc]["sequence"])
            out.append(ChainMap(chain, poly, acc, unp_to_res, label_to_unp, info))
    return out


def catalytic_cores(maps: list[ChainMap], resolved_by_acc: dict[str, dict]) -> list[ChainMap]:
    """Chains that carry a catalytic-Ser candidate."""
    return [m for m in maps if any(p in m.unp_to_res for p in resolved_by_acc[m.accession]["triad_candidates"]["S"])]


def unit_members(model: StructureModel, core: ChainMap, maps: list[ChainMap], resolved_entity: dict,
                 radius: float = 15.0) -> list[ChainMap]:
    """Core chain plus same-accession chains of the same molecule copy (e.g. chymotrypsin B + C chains).

    A chain belongs to the unit when any of its heavy atoms lies within ``radius`` Å of the core's catalytic
    Ser OG; this separates copies in the asymmetric unit.
    """
    ser_pos = next(p for p in resolved_entity["triad_candidates"]["S"] if p in core.unp_to_res)
    ser = model.get(core.unp_to_res[ser_pos])
    og = ser.atom("OG") if ser else None
    members = [core]
    if og is None:
        return members
    for m in maps:
        if m is core or m.accession != core.accession or m.chain == core.chain:
            continue
        coords = model.coords_of(m.unp_to_res.values())
        if len(coords) and min_distance(coords, og.xyz[None, :]) <= radius:
            members.append(m)
    return members


def assess_unit(model: StructureModel, members: list[ChainMap], resolved_entity: dict,
                excluded_isoforms: dict[str, str], elig, salt_bridge_check: bool) -> ChainAssessment:
    core = members[0]
    acc = resolved_entity["accession"]
    unp_seq = resolved_entity["sequence"]
    unp_to_res: dict[int, ResidueId] = {}
    construct: set[int] = set()
    for m in members:
        for pos, rid in m.unp_to_res.items():
            unp_to_res.setdefault(pos, rid)
        construct.update(m.label_to_unp.values())

    sp0, sp1 = resolved_entity["sp_domain"]
    seen: dict[int, bool] = {}
    for m in members:
        seq = m.polymer["sequence"]
        for label, unp in m.label_to_unp.items():
            if sp0 <= unp <= sp1 and 0 < label <= len(seq) and unp not in seen:
                seen[unp] = seq[label - 1] == unp_seq[unp - 1]
    sp_identity = sum(seen.values()) / len(seen) if seen else 0.0
    sp_coverage = len(seen) / (sp1 - sp0 + 1)

    excl: dict[str, float] = {}
    intended_ident = max(align_sequences(m.polymer["sequence"], unp_seq).identity for m in members)
    for iso, seq in excluded_isoforms.items():
        excl[iso] = round(max(align_sequences(m.polymer["sequence"], seq).identity for m in members), 3)

    triad = assess_triad(model, unp_to_res, resolved_entity, elig.triad.his_ne2_ser_og_max_A,
                         elig.triad.his_nd1_asp_od_max_A)
    union_label = {i: u for i, u in enumerate(sorted(construct))}  # only the value set matters for activation
    act = assess_activation(model, unp_to_res, union_label, resolved_entity, salt_bridge_check,
                            elig.activation.salt_bridge_max_A, elig.activation.peptide_bond_max_A)
    muts = []
    for m in members:
        muts += find_mutations(m.polymer["sequence"], m.label_to_unp, unp_seq,
                               model.label_to_auth(m.chain, m.polymer["entity_id"]))
    observed_sp = sum(1 for p in range(sp0, sp1 + 1) if p in unp_to_res) / (sp1 - sp0 + 1)
    ca = ChainAssessment(core.chain, core.polymer["entity_id"], acc,
                         "; ".join(sorted({m.info["source"] for m in members})), round(sp_identity, 4),
                         round(sp_coverage, 4), excl, triad, act, muts, round(observed_sp, 4))
    ca.member_chains = [m.chain for m in members]
    if sp_identity < elig.min_sp_domain_identity:
        ca.issues.append(f"catalytic-domain identity {sp_identity:.2f} to {resolved_entity['isoform']} "
                         f"< {elig.min_sp_domain_identity}")
    if sp_coverage < elig.min_sp_domain_coverage:
        ca.issues.append(f"Peptidase S1 domain coverage {sp_coverage:.2f} < {elig.min_sp_domain_coverage}")
    for iso, ident in excl.items():
        if ident > intended_ident:
            ca.issues.append(f"sequence is closer to excluded isoform {iso} ({ident:.2f}) than to "
                             f"{resolved_entity['isoform']} ({intended_ident:.2f})")
    if triad["mutated"]:
        ca.issues.append("catalytic triad mutated: " + ", ".join(f"{m['expected']}→{m['observed']} {m['residue']}"
                                                                   for m in triad["mutated"]))
    elif not triad["complete"]:
        ca.issues.append("catalytic triad not completely modelled")
    elif not triad["geometry_ok"]:
        ca.flags.append("triad geometry outside limits")
    if act["state"] == "zymogen":
        ca.issues.append("zymogen / inactive precursor: " + "; ".join(act["evidence"]))
    elif act["state"] == "uncertain":
        ca.flags.append("activation state uncertain: " + "; ".join(act["evidence"]))
    return ca


# --------------------------------------------------------------------------- pocket quality


def pocket_quality(model: StructureModel, ligand_coords: np.ndarray, radius: float,
                   validation: dict[ResidueId, list[ValidationResidue]] | None,
                   mutations: list[dict[str, Any]], exclude: set[ResidueId]) -> dict[str, Any]:
    pocket = model.residues_within(ligand_coords, radius, polymer_only=True, exclude=exclude)
    n = len(pocket)
    complete = [side_chain_complete(model.get(r)) for r in pocket]
    incomplete = [str(r) for r, c in zip(pocket, complete) if c is False]
    alt = [str(r) for r in pocket if model.get(r).altlocs]
    rsrz_out, rsrz_known = [], 0
    if validation:
        for r in pocket:
            vals = [v.rsrz for v in validation.get(r, []) if v.rsrz is not None]
            if vals:
                rsrz_known += 1
                if max(vals) > 2.0:
                    rsrz_out.append(str(r))
    mut_in_pocket = [m for m in mutations if m.get("residue") and ResidueId.parse(m["residue"]) in pocket]
    # Missing residues near the pocket: unobserved SEQRES gaps whose flanking observed residues are close.
    missing_near = []
    for chain in sorted({r.chain for r in pocket}):
        recs = [rec for rec in model.chain_residues(chain) if rec.label_seq is not None and not rec.het]
        for a, b in zip(recs, recs[1:]):
            if b.label_seq - a.label_seq > 1:
                d = min(min_distance(a.coords(), ligand_coords), min_distance(b.coords(), ligand_coords))
                if d <= radius + 4.0:
                    missing_near.append({"after": str(a.rid), "before": str(b.rid),
                                         "n_missing": b.label_seq - a.label_seq - 1, "flank_distance": round(d, 2)})
    return {
        "n_residues": n,
        "residues": [str(r) for r in sorted(pocket)],
        "incomplete_side_chains": incomplete,
        "completeness": round(1 - len(incomplete) / n, 4) if n else None,
        "missing_segments_near": missing_near,
        "altloc_residues": alt,
        "rsrz_outliers": rsrz_out,
        "rsrz_known": rsrz_known,
        "engineered_mutations": mut_in_pocket,
    }
