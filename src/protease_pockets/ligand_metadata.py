"""Ligand identification and annotation (Phase 1.3).

Ligands are taken from the mmCIF coordinates and annotated with Chemical Component Dictionary data
(via the RCSB Data API record of the entry). Covalently connected non-polymer components are grouped
into one ligand. Non-target polymer chains that reach the catalytic serine are annotated as
polypeptide inhibitors (user decision D3).
"""

from __future__ import annotations

import logging
from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np

from .mmcif_utils import ResidueRec, StructureModel, min_distance
from .residues import ResidueId

log = logging.getLogger(__name__)

LIGAND_CLASSES = ("small_molecule", "covalent_small_molecule", "polypeptide_inhibitor", "fragment_like",
                  "additive")


@dataclass
class LigandGroup:
    key: str  # e.g. "A:A1A1Z:703" or "H:0G6:1"
    components: list[str]
    residues: list[str]
    chain: str
    n_heavy_modelled: int
    n_heavy_expected: int | None
    completeness: float | None
    altlocs: list[str]
    mean_occupancy: float
    covalent_links: list[dict[str, Any]]
    covalent: bool
    min_dist_ser_og: float | None = None
    min_dist_his_ne2: float | None = None
    catalytic_chain: str | None = None
    in_active_site: bool = False
    rscc: float | None = None
    rsr: float | None = None
    q_score: float | None = None
    ccd: dict[str, Any] = field(default_factory=dict)
    stereo_check: dict[str, Any] = field(default_factory=dict)
    ligand_class: str = "small_molecule"
    class_reasons: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class PolypeptidePartner:
    chain: str
    entity_id: str
    description: str | None
    length: int | None
    uniprot: list[str]
    min_dist_ser_og: float | None
    closest_residue: str | None
    in_active_site: bool
    catalytic_chain: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _components_by_comp(nonpolymers: list[dict]) -> dict[str, dict]:
    return {n["comp_id"]: n for n in nonpolymers if n.get("comp_id")}


def group_ligands(model: StructureModel, exclude_comps: set[str]) -> list[list[ResidueRec]]:
    """Non-polymer residues (excluding additives) grouped by covalent links between them."""
    recs = [r for r in model.nonpolymer_residues() if r.name.upper() not in exclude_comps]
    ids = {r.rid for r in recs}
    parent = {r.rid: r.rid for r in recs}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for c in model.connections():
        if c.conn_type.lower().startswith("covale") and c.a in ids and c.b in ids:
            parent[find(c.a)] = find(c.b)
    groups: dict[ResidueId, list[ResidueRec]] = {}
    for r in recs:
        groups.setdefault(find(r.rid), []).append(r)
    return [sorted(g, key=lambda r: r.rid) for _, g in sorted(groups.items())]


def covalent_links(model: StructureModel, group: list[ResidueRec], fallback_A: float) -> list[dict[str, Any]]:
    gids = {r.rid for r in group}
    out = []
    for c in model.connections():
        if not c.conn_type.lower().startswith("covale"):
            continue
        if (c.a in gids) == (c.b in gids):
            continue
        lig, prot = (c, (c.b, c.b_name, c.b_atom)) if c.a in gids else (c, (c.a, c.a_name, c.a_atom))
        prot_rec = model.get(prot[0])
        if prot_rec is None or prot_rec.het:
            continue  # only links to polymer residues count as covalent binding to the protein
        out.append({"protein_residue": str(prot[0]), "protein_resname": prot[1], "protein_atom": prot[2],
                    "ligand_atom": c.a_atom if c.a in gids else c.b_atom, "source": "struct_conn",
                    "distance": c.distance})
    if out:
        return out
    # Fallback: very short ligand–protein contacts without a struct_conn record.
    lig_atoms = [(r, a) for r in group for a in r.heavy_atoms()]
    if not lig_atoms:
        return out
    lig_xyz = np.array([a.xyz for _, a in lig_atoms])
    for rid, rec in model.residues.items():
        if rec.het or rec.label_seq is None:
            continue
        for pa in rec.heavy_atoms():
            d = np.sqrt(((lig_xyz - pa.xyz) ** 2).sum(-1))
            k = int(d.argmin())
            if d[k] < fallback_A:
                out.append({"protein_residue": str(rid), "protein_resname": rec.name, "protein_atom": pa.name,
                            "ligand_atom": lig_atoms[k][1].name, "source": "distance", "distance": round(float(d[k]), 3)})
    return out


def _pdb_block(group: list[ResidueRec]) -> str:
    lines = []
    serial = 1
    for r in group:
        for a in r.heavy_atoms():
            name = a.name if len(a.name) == 4 else f" {a.name:<3s}"
            lines.append(f"HETATM{serial:5d} {name:4s} {r.name[:3]:>3s} A{1:4d}    "
                         f"{a.xyz[0]:8.3f}{a.xyz[1]:8.3f}{a.xyz[2]:8.3f}  1.00 20.00          {a.element:>2s}")
            serial += 1
    lines.append("END")
    return "\n".join(lines)


def stereo_check(group: list[ResidueRec], smiles: str | None, inchikey: str | None) -> dict[str, Any]:
    """Compare the modelled ligand with its CCD definition (bond orders from the CCD template).

    Returns ``status``: ``identical`` (full InChIKey match), ``stereo_or_protonation_differs``
    (connectivity layer matches), ``different`` or ``not_checked`` (with reason).
    """
    if len(group) != 1:
        return {"status": "not_checked", "reason": "multi-component ligand"}
    if not smiles or not inchikey:
        return {"status": "not_checked", "reason": "no CCD SMILES/InChIKey"}
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import AllChem

        RDLogger.DisableLog("rdApp.*")
        template = Chem.MolFromSmiles(smiles)
        mol = Chem.MolFromPDBBlock(_pdb_block(group), removeHs=True, proximityBonding=True, sanitize=False)
        if template is None or mol is None:
            return {"status": "not_checked", "reason": "RDKit could not parse template or coordinates"}
        if mol.GetNumAtoms() != template.GetNumHeavyAtoms():
            return {"status": "not_checked",
                    "reason": f"modelled heavy atoms {mol.GetNumAtoms()} != CCD {template.GetNumHeavyAtoms()}"}
        mol = AllChem.AssignBondOrdersFromTemplate(template, mol)
        Chem.AssignStereochemistryFrom3D(mol)
        key = Chem.MolToInchiKey(mol)
    except Exception as exc:  # noqa: BLE001 - chemistry perception failures are reported, not fatal
        return {"status": "not_checked", "reason": f"RDKit: {type(exc).__name__}: {str(exc)[:120]}"}
    if key == inchikey:
        status = "identical"
    elif key.split("-")[0] == inchikey.split("-")[0]:
        status = "stereo_or_protonation_differs"
    else:
        status = "different"
    return {"status": status, "modelled_inchikey": key, "ccd_inchikey": inchikey}


def annotate_ligands(model: StructureModel, entry: dict, catalytic: dict[str, dict[str, ResidueId]],
                     lig_cfg, exclude_comps: set[str]) -> list[LigandGroup]:
    """Annotate all non-additive ligand groups.

    ``catalytic``: chain → {"ser": ResidueId, "his": ResidueId} for every catalytic chain.
    """
    comps = _components_by_comp(entry.get("nonpolymers", []))
    inst_val = {}
    for comp in comps.values():
        for inst in comp.get("instances", []):
            inst_val[(inst.get("auth_chain"), str(inst.get("auth_seq_id")), comp["comp_id"])] = inst
    out = []
    for group in group_ligands(model, exclude_comps):
        names = [r.name for r in group]
        heavy = sum(len(r.heavy_atoms()) for r in group)
        expected = sum((comps.get(n, {}).get("heavy_atoms") or 0) for n in names) or None
        links = covalent_links(model, group, lig_cfg.covalent_fallback_distance_A)
        lg = LigandGroup(
            key=f"{group[0].rid.chain}:{'+'.join(names)}:{group[0].rid.number_label}",
            components=names, residues=[str(r.rid) for r in group], chain=group[0].rid.chain,
            n_heavy_modelled=heavy, n_heavy_expected=expected,
            completeness=round(min(1.0, heavy / expected), 4) if expected else None,
            altlocs=sorted({a for r in group for a in r.altlocs}),
            mean_occupancy=round(float(np.mean([r.mean_occupancy for r in group])), 3),
            covalent_links=links, covalent=bool(links),
        )
        coords = np.vstack([r.coords() for r in group if len(r.coords())]) if heavy else np.zeros((0, 3))
        best = None
        for chain, cat in catalytic.items():
            ser, his = model.get(cat.get("ser")), model.get(cat.get("his"))
            d_ser = min_distance(coords, np.array([ser.atom("OG").xyz])) if ser and ser.atom("OG") else None
            d_his = min_distance(coords, np.array([his.atom("NE2").xyz])) if his and his.atom("NE2") else None
            d = min(x for x in (d_ser, d_his, float("inf")) if x is not None)
            if best is None or d < best[0]:
                best = (d, chain, d_ser, d_his)
        if best:
            lg.catalytic_chain = best[1]
            lg.min_dist_ser_og = None if best[2] is None else round(best[2], 2)
            lg.min_dist_his_ne2 = None if best[3] is None else round(best[3], 2)
            lg.in_active_site = best[0] <= lig_cfg.active_site_distance_A
        v = inst_val.get((group[0].rid.chain, str(group[0].rid.seqnum), names[0]))
        if v:
            lg.rscc, lg.rsr, lg.q_score = v.get("val_RSCC"), v.get("val_RSR"), v.get("val_Q_score")
        c0 = comps.get(names[0], {})
        lg.ccd = {k: c0.get(k) for k in ("comp_id", "name", "formula", "formula_weight", "smiles", "smiles_stereo",
                                         "inchikey", "heavy_atoms", "chiral_atoms", "chem_comp_type", "drugbank_id",
                                         "drugbank_groups", "drugbank_name", "bird_prd_id", "bird_class", "related")}
        lg.stereo_check = stereo_check(group, c0.get("smiles_stereo") or c0.get("smiles"), c0.get("inchikey"))
        out.append(lg)
    return out


def classify_ligand(lg: LigandGroup, entry: dict, lig_cfg) -> None:
    """Provisional class (fragment status is finalised in selection once evidence is known)."""
    reasons = []
    text = " ".join(filter(None, [entry.get("title"), entry.get("keywords")]
                           + [g.get("title") or "" for g in entry.get("deposit_groups", [])])).lower()
    hits = [k for k in lig_cfg.fragment.keywords if k.lower() in text]
    if hits:
        reasons.append(f"fragment-screening context in entry metadata: {hits}")
    expected = lg.n_heavy_expected or lg.n_heavy_modelled
    if expected <= lig_cfg.fragment.max_heavy_atoms:
        reasons.append(f"small ligand ({expected} heavy atoms ≤ {lig_cfg.fragment.max_heavy_atoms})")
    if lg.covalent:
        lg.ligand_class = "covalent_small_molecule"
        reasons.append("covalent link to " + ", ".join(f"{l['protein_residue']} {l['protein_atom']}"
                                                         for l in lg.covalent_links[:3]))
    else:
        lg.ligand_class = "small_molecule"
    lg.class_reasons = reasons
    if hits or expected <= lig_cfg.fragment.max_heavy_atoms:
        lg.class_reasons.append("provisionally fragment-like; final decision uses affinity/drug evidence")
        lg.ligand_class = "fragment_like"


def polypeptide_partners(model: StructureModel, entry: dict, catalytic: dict[str, dict[str, ResidueId]],
                         max_dist: float) -> list[PolypeptidePartner]:
    out = []
    for poly in entry.get("polymers", []):
        if poly.get("is_target") or poly.get("polymer_type") != "Protein":
            continue
        for chain in model.polymer_chains(poly["entity_id"]):
            recs = model.residues_of(chain, poly["entity_id"])
            best = (None, None, None)
            for cat_chain, cat in catalytic.items():
                ser = model.get(cat.get("ser"))
                og = ser.atom("OG") if ser else None
                if og is None:
                    continue
                for rec in recs:
                    rc = rec.coords()
                    if not len(rc):
                        continue
                    d = min_distance(rc, np.array([og.xyz]))
                    if best[0] is None or d < best[0]:
                        best = (d, rec.rid, cat_chain)
            out.append(PolypeptidePartner(
                chain=chain, entity_id=poly["entity_id"], description=poly.get("description"),
                length=poly.get("length"), uniprot=poly.get("uniprot", []),
                min_dist_ser_og=None if best[0] is None else round(best[0], 2),
                closest_residue=f"{best[1]} {model.get(best[1]).name}" if best[1] else None,
                in_active_site=best[0] is not None and best[0] <= max_dist, catalytic_chain=best[2]))
    return out
