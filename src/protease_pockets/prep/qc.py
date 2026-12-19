"""Quality-control evaluation (Spec 3.3): turns the measurements of ``schrodinger.prep_qc`` plus the export result into
flagged items. REPORT-ONLY (D33): an item is ``ok``, ``info``, ``expected`` (a known, documented deviation such as the
self-inhibited Factor D triad, D16) or ``manual_review``; nothing here fails a run."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

from .config import PrepConfig

STATUSES = ("ok", "info", "expected", "manual_review")


@dataclass
class Item:
    topic: str
    status: str
    summary: str
    detail: Any = None


def _pairs(rows: list[dict], n: int = 3) -> str:
    return "; ".join(f"{r['atoms']} ({r['distance']} A)" for r in rows[:n])


def _mk(topic: str, bad: bool, ok_text: str, bad_text: str, detail: Any = None, expected: bool = False) -> Item:
    if not bad:
        return Item(topic, "ok", ok_text, detail)
    return Item(topic, "expected" if expected else "manual_review", bad_text, detail)


def evaluate(m: dict, outcheck: dict, export: dict, plan: dict, cfg: PrepConfig, target: str) -> list[Item]:
    q = cfg.qc
    items: list[Item] = []
    # 1 identity / chains ----------------------------------------------------------------------------------------
    man = plan.get("manifest_accession")
    if man:
        items.append(_mk("Protein identity", man != plan["accession"], f"accession {plan['accession']} = selection manifest",
                         f"accession {plan['accession']} differs from the selection manifest {man}"))
    low = [c for c in m["chains"] if c["identity"] is not None and c["identity"] < q.chain_identity_min]
    items.append(_mk("Chain assignment", bool(low), "; ".join(
        f"chain {c['chain']} {c['range'][0]}-{c['range'][1]}: {c['n_residues']} residues, identity "
        f"{c['identity']:.3f}" + (f", {c['n_outside_uniprot_sequence']} outside UniProt" if c["n_outside_uniprot_sequence"] else "")
        for c in m["chains"]), f"identity below {q.chain_identity_min} in chain(s) {[c['chain'] for c in low]}", m["chains"]))
    # 2 catalytic domain -----------------------------------------------------------------------------------------
    d = m["domain"]
    if d.get("domain"):
        frac = d["n_present"] / d["n_expected"] if d["n_expected"] else 0.0
        items.append(_mk("Catalytic domain", frac < q.domain_coverage_min,
                         f"Peptidase S1 domain {d['domain'][0]}-{d['domain'][1]}: {d['n_present']}/{d['n_expected']} residues present",
                         f"only {d['n_present']}/{d['n_expected']} domain residues present; missing {d['missing'][:12]}", d))
    else:
        items.append(Item("Catalytic domain", "manual_review", "UniProt lists no Peptidase S1 domain for this entry"))
    # 3 triad ----------------------------------------------------------------------------------------------------
    t = m["triad"]
    bad_t = [k for k, v in t.items() if v["position"] is not None and not (v["present"] and v.get("type_ok"))]
    items.append(_mk("Catalytic triad", bool(bad_t), "His/Asp/Ser present with the expected residue types"
                     + (" (Asp position ambiguous in UniProt, not checked)" if any(v["position"] is None for v in t.values()) else ""),
                     f"triad residue(s) missing or of the wrong type: {bad_t}", t))
    geo = (outcheck.get("triad") or {}).get("geometry", {})
    hs = geo.get("His NE2 - Ser OG (A)")
    if hs is not None:
        neg = target in q.negative_control_targets
        items.append(_mk("Triad geometry", hs > q.triad_his_ser_max, f"His NE2 - Ser OG {hs} A (<= {q.triad_his_ser_max})",
                         f"His NE2 - Ser OG {hs} A (> {q.triad_his_ser_max}); not in the active geometry"
                         + (" - expected for the negative control (D16)" if neg else ""), geo, expected=neg))
    # 4 gaps -----------------------------------------------------------------------------------------------------
    near = [g for g in m["gaps"] if g["near_site"]]
    open_ = [g for g in near if g["still_missing"]]
    items.append(_mk("Missing residues near the site", bool(open_), (
        "no unresolved residues near the ligand" if not near else
        "gaps near the ligand were built by Prime: " + ", ".join(f"{g['chain']}{g['first']}-{g['last']} ({g['flank_to_ligand']} A)" for g in near)),
        "unresolved residues near the ligand: " + ", ".join(
            f"{g['chain']}{g['first']}-{g['last']} ({g['still_missing']} missing, flank {g['flank_to_ligand']} A)" for g in open_), m["gaps"]))
    if near and not open_:
        items[-1].status = "info"
    # 5 bond orders / protonation --------------------------------------------------------------------------------
    v = m["valence"]
    items.append(_mk("Bond orders and valences", v["n_invalid"] > 0, f"{v['n_checked']} atoms checked, all valences consistent",
                     f"{v['n_invalid']} atoms with an inconsistent valence: {v['examples'][:5]}", v))
    sp = m["site_protonation"]
    items.append(Item("Binding-site protonation", "info", ", ".join(f"{r['residue']} {r['state']}" for r in sp
                                                                      if r["state"] not in ("neutral", None))
                      or "all ionisable binding-site residues in their default state", sp))
    # 6 clashes --------------------------------------------------------------------------------------------------
    c = m["clashes"]
    ins = c.get("in_site", {"count": 0, "worst": [], "heavy": {"count": 0, "worst": []}})
    hv = ins["heavy"]
    items.append(_mk("Steric clashes", hv["count"] > q.site_clash_max,
                     f"{hv['count']} heavy-atom clashes in the binding site (limit {q.site_clash_max}); "
                     f"{ins['count']} contacts involving hydrogens or hydrogen-bond pairs are only reported "
                     f"({c['count']} in the whole structure)",
                     f"{hv['count']} heavy-atom clashes involve the binding site (limit {q.site_clash_max}); worst: {_pairs(hv['worst'])}", c))
    # 7 covalent bonds -------------------------------------------------------------------------------------------
    cv = m["covalent"]
    items.append(_mk("Covalent bonds", bool(cv["unexpected"]), f"{cv['peptide']} peptide bonds, {cv['disulfide']} disulfides"
                     + (f", ligand-protein bond present in the source: {[b['bond'] for b in cv['ligand_protein']]}" if cv["ligand_protein"] else ""),
                     f"unexpected covalent bonds: {cv['unexpected'][:5]}", cv))
    # 8 ligand geometry ------------------------------------------------------------------------------------------
    g = m.get("ligand_geometry")
    if g:
        items.append(_mk("Ligand geometry", g["max_bond_delta"] > q.ligand_bond_delta_max or g["max_angle_delta"] > q.ligand_angle_delta_max,
                         f"{g['n_bonds']} bonds / {g['n_angles']} angles vs deposited: max bond change {g['max_bond_delta']} A, "
                         f"max angle change {g['max_angle_delta']} deg",
                         f"ligand geometry changed: max bond {g['max_bond_delta']} A (limit {q.ligand_bond_delta_max}), "
                         f"max angle {g['max_angle_delta']} deg (limit {q.ligand_angle_delta_max})", g))
    # 9 waters ---------------------------------------------------------------------------------------------------
    w = m.get("site_waters")
    if w:
        frac = len(w["lost"]) / w["original"] if w["original"] else 0.0
        items.append(_mk("Binding-site waters", frac > q.site_water_loss_max_fraction,
                         f"within {w['radius']} A of the ligand: {w['original']} original, {w['retained']} retained, "
                         f"{w['prepared']} prepared ({w['new_in_prepared']} without an original counterpart)",
                         f"{len(w['lost'])} of {w['original']} original binding-site waters not found in the prepared structure: {w['lost'][:5]}", w))
    # 10 exported files ------------------------------------------------------------------------------------------
    if export:
        bad = [f"{k} {f}: {x['reasons']}" for k, vv in export.get("coordinate_exports", {}).items() for f, x in vv.items()
               if not x["faithful_coordinates"]]
        items.append(_mk("Coordinate exports (PDB, mmCIF)", bool(bad), "atoms, residues and coordinates survive the round trip in all six files "
                         "(bond orders and connectivity are not stored; the MAEGZ is authoritative)", f"round trip not faithful: {bad[:3]}"))
        am = export.get("atom_map", {})
        items.append(_mk("Atom mapping to the source mmCIF", am.get("unmapped_heavy", 0) > 0,
                         f"{am.get('rows')} atoms mapped: {am.get('source')} from the source, {am.get('added_hydrogen')} added hydrogens, "
                         f"{am.get('built_by_prime')} built by Prime",
                         f"{am.get('unmapped_heavy')} heavy atoms without a source counterpart: {am.get('unmapped_heavy_atoms', [])[:5]}", am))
        for dev in export.get("deviations", []):
            items.append(Item("Deviation from the reference protocol", "info", dev))
    return items


def to_dict(items: list[Item]) -> dict[str, Any]:
    counts = {s: sum(1 for i in items if i.status == s) for s in STATUSES}
    return {"items": [asdict(i) for i in items], "counts": counts, "manual_review": [i.topic for i in items if i.status == "manual_review"]}
