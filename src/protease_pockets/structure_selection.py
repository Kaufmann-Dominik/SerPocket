"""Structure selection: Tier A pre-screen, hard eligibility, weighted scoring, robustness, shortlist.

The pre-screen only decides which entries receive the (more expensive) structure-level analysis.
It is not a selection criterion: every Tier B entry is judged by the full eligibility rules and score.
"""

from __future__ import annotations

import logging
from typing import Any

import numpy as np

log = logging.getLogger(__name__)


def anchor_score(x: float | None, anchors: list[tuple[float, float]]) -> float | None:
    """Piecewise-linear interpolation between (x, score) anchors, clipped at both ends."""
    if x is None:
        return None
    pts = sorted(anchors)
    if x <= pts[0][0]:
        return float(pts[0][1])
    if x >= pts[-1][0]:
        return float(pts[-1][1])
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if x0 <= x <= x1:
            return float(y0 + (y1 - y0) * (x - x0) / (x1 - x0))
    return None  # pragma: no cover


def sp_overlap(polymer: dict, accession: str, sp_domain: tuple[int, int]) -> float:
    """Fraction of the UniProt Peptidase S1 domain covered by the entity's SIFTS alignment."""
    lo, hi = sp_domain
    covered: set[int] = set()
    for aln in polymer.get("uniprot_alignments", []):
        if aln.get("accession") != accession:
            continue
        for _ent, ref, length in aln["regions"]:
            covered.update(p for p in range(ref, ref + length) if lo <= p <= hi)
    return len(covered) / (hi - lo + 1)


def drugbank_groups(nonpolymer: dict) -> set[str]:
    groups = nonpolymer.get("drugbank_groups") or []
    if isinstance(groups, str):
        groups = groups.replace(";", ",").split(",")
    return {g.strip().lower() for g in groups if g and g.strip()}


def is_additive(comp_id: str | None, lig_cfg) -> bool:
    c = (comp_id or "").upper()
    return c in lig_cfg.additives or c in lig_cfg.amino_acid_components


def prescreen(entries: list[dict], resolved_target: dict, cfg, chembl_phase: dict[str, float | None]) -> list[dict]:
    """Tier A: metadata-only checks and an ordering score for choosing Tier B entries."""
    elig, lig = cfg.eligibility, cfg.ligands
    ents = {e["accession"]: e for e in resolved_target["entities"]}
    out = []
    for e in entries:
        reasons: list[str] = []
        target_polys = [p for p in e["polymers"] if p["is_target"]]
        accession = next((a for p in target_polys for a in p["uniprot"] if a in ents), None)
        cover = 0.0
        if accession:
            sp = tuple(ents[accession]["sp_domain"])
            cover = max((sp_overlap(p, accession, sp) for p in target_polys), default=0.0)
        if not accession:
            reasons.append("no polymer entity mapped to the target accession")
        elif cover < 0.5:
            reasons.append(f"Peptidase S1 domain coverage {cover:.2f} < 0.5 (no catalytic domain in construct)")
        res = e.get("resolution")
        is_em = (e.get("method") or "").upper() == "EM" or "ELECTRON MICROSCOPY" in e.get("methods", [])
        limit = elig.max_resolution_em_A if is_em else elig.max_resolution_xray_A
        if res is None:
            reasons.append("no resolution reported")
        elif res > limit:
            reasons.append(f"resolution {res:.2f} Å > {limit} Å")
        ligands = [n for n in e["nonpolymers"] if not is_additive(n.get("comp_id"), lig)]
        partners = [p for p in e["polymers"] if not p["is_target"] and p.get("polymer_type") == "Protein"]
        if not ligands and not partners:
            reasons.append("no candidate ligand (only additives/ions) and no polypeptide partner")
        affinity_comps = {a.get("comp_id") for a in e.get("binding_affinity", [])}
        phases = [chembl_phase.get(n.get("inchikey")) for n in ligands]
        phases = [p for p in phases if p is not None]
        max_phase = max(phases) if phases else None
        drugbank = any(g in drugbank_groups(n) for n in ligands for g in ("approved", "investigational"))
        has_aff = any(n.get("comp_id") in affinity_comps for n in ligands)
        res_score = anchor_score(res, cfg.scoring.resolution_anchors) or 0.0
        rfree_score = anchor_score(e.get("rfree"), cfg.scoring.pocket.rfree_anchors)
        # Ligand kind: chemically defined small molecules above fragment size first, then polypeptides.
        big = [n for n in ligands if (n.get("heavy_atoms") or 0) > lig.fragment.max_heavy_atoms]
        kind = 1.0 if big else (0.5 if partners else 0.0)
        prescore = 0.35 * res_score + 0.10 * (rfree_score if rfree_score is not None else 0.5) \
            + 0.20 * kind + 0.20 * (1.0 if (max_phase or 0) >= 1 or drugbank else 0.0) \
            + 0.15 * (1.0 if has_aff else 0.0)
        always = bool(not reasons and (((max_phase or 0) >= 1) or drugbank
                                       or (cfg.tiers.always_include_direct_affinity and has_aff)))
        out.append({"pdb_id": e["pdb_id"], "accession": accession, "sp_coverage": round(cover, 3),
                    "passes": not reasons, "reasons": reasons, "prescore": round(prescore, 4),
                    "always_include": always, "max_phase": max_phase, "drugbank_flag": drugbank,
                    "binder_kind": "small_molecule" if big else ("polypeptide" if partners else "small_ligand_only"),
                    "rcsb_affinity": has_aff, "n_ligands": len(ligands), "n_partners": len(partners)})
    return out


def tier_b_ids(pre: list[dict], top_k: int, top_k_polypeptide: int) -> list[str]:
    """Per entity accession: top K small-molecule entries, top K' polypeptide-only entries (by prescore,
    ties by PDB id), plus every always-include entry."""
    chosen: set[str] = set()
    buckets: dict[tuple[str, str], list[dict]] = {}
    for p in pre:
        if p["passes"]:
            kind = "polypeptide" if p["binder_kind"] == "polypeptide" else "small"
            buckets.setdefault((p["accession"], kind), []).append(p)
    for (_acc, kind), items in buckets.items():
        items.sort(key=lambda p: (-p["prescore"], p["pdb_id"]))
        k = top_k_polypeptide if kind == "polypeptide" else top_k
        chosen.update(p["pdb_id"] for p in items[:k])
        chosen.update(p["pdb_id"] for p in items if p["always_include"])
    return sorted(chosen)


# =========================================================================== Tier B: eligibility & scoring

SUBSCORES = ("pocket", "ligand", "affinity", "drug", "resolution")


def _override(overrides: list[dict], target: str, pdb_id: str, rule: str) -> dict | None:
    for o in overrides or []:
        if o.get("target") == target and o.get("pdb_id") == pdb_id and o.get("rule") == rule:
            return o
    return None


def primary_chain(entry: dict) -> dict | None:
    return next((c for c in entry.get("chains", []) if c["chain"] == entry.get("primary_chain")), None)


def primary_ligand(entry: dict) -> dict | None:
    pb = entry.get("primary_binder")
    if not pb or pb["kind"] != "ligand":
        return None
    return next((l for l in entry["ligands"] if l["key"] == pb["key"]), None)


def binder_evidence(entry: dict, evidence: dict) -> dict | None:
    pb = entry.get("primary_binder")
    if not pb:
        return None
    if pb["kind"] == "polypeptide":
        return evidence.get("polypeptides", {}).get(f"{entry['pdb_id']}:{pb['key'].split(':')[0]}")
    lg = primary_ligand(entry)
    key = lg["ccd"].get("inchikey") or f"CCD:{lg['ccd'].get('comp_id')}"
    return evidence.get("ligands", {}).get(key)


def eligibility(target_id: str, entry: dict, cand: dict, ev: dict | None, cfg, overrides: list[dict],
                is_em: bool) -> tuple[bool, list[str], list[str]]:
    """Hard eligibility (spec 1.6: applied before any weighting). Returns (eligible, reasons, flags)."""
    reasons: list[str] = []
    flags: list[str] = []
    pid = entry["pdb_id"]
    if "error" in entry:
        return False, [f"annotation failed: {entry['error']}"], flags
    ch = primary_chain(entry)
    if ch is None:
        return False, ["no catalytic chain of the target found"], flags
    for issue in ch["issues"]:
        rule = "activation" if issue.startswith("zymogen") else "identity"
        o = _override(overrides, target_id, pid, rule)
        if o and o.get("action") == "allow":
            flags.append(f"override ({rule}): {o.get('justification')}")
        else:
            reasons.append(issue)
    flags += ch["flags"]
    res = cand.get("resolution")
    limit = cfg.eligibility.max_resolution_em_A if is_em else cfg.eligibility.max_resolution_xray_A
    if res is None or res > limit:
        o = _override(overrides, target_id, pid, "resolution")
        if o and o.get("action") == "allow":
            flags.append(f"override (resolution): {o.get('justification')}")
        else:
            reasons.append(f"resolution {res} Å exceeds {limit} Å")
    elif res > cfg.eligibility.preferred_resolution_A:
        flags.append(f"resolution {res} Å above the preferred {cfg.eligibility.preferred_resolution_A} Å")
    pb = entry.get("primary_binder")
    if not pb:
        reasons.append("no ligand or polypeptide inhibitor in the catalytic site")
        return not reasons, reasons, flags
    if pb["ligand_class"] == "fragment_like":
        lg = primary_ligand(entry)
        context = any("fragment-screening" in r for r in (lg or {}).get("class_reasons", []))
        aff_ok = ev and ev.get("affinity_class") in ("direct_ki_kd", "direct_ic50", "direct_kinetic", "qualified")
        drug_ok = ev and ev.get("drug", {}).get("status") in ("approved", "clinical", "preclinical")
        o = _override(overrides, target_id, pid, "fragment")
        if o and o.get("action") == "allow":
            flags.append(f"override (fragment): {o.get('justification')}")
        elif context or not (aff_ok or drug_ok):
            reasons.append("primary ligand is fragment-like (" + "; ".join((lg or {}).get("class_reasons", [])) + ")")
        else:
            flags.append("small ligand retained: experimental affinity or drug status is reported")
    if is_em:
        lg = primary_ligand(entry)
        q = (lg or {}).get("q_score")
        if q is None or q < cfg.eligibility.min_em_ligand_q_score:
            flags.append(f"cryo-EM: ligand Q-score {q} — local pocket/ligand density needs manual review")
    o = _override(overrides, target_id, pid, "reject")
    if o and o.get("action") == "reject":
        reasons.append(f"manual rejection: {o.get('justification')}")
    return not reasons, reasons, flags


def subscores(entry: dict, cand: dict, ev: dict | None, cfg) -> tuple[dict[str, float], dict[str, Any], list[str]]:
    """Five sub-scores in [0, 1] plus their components. Missing inputs score 0 and are flagged."""
    sc = cfg.scoring
    comp: dict[str, Any] = {}
    missing: list[str] = []
    # --- pocket / structure quality
    pk = entry.get("pocket") or {}
    n = pk.get("n_residues") or 0
    parts = {}
    parts["completeness"] = pk.get("completeness")
    if parts["completeness"] is not None and pk.get("missing_segments_near"):
        parts["completeness"] = max(0.0, parts["completeness"] - 0.1 * len(pk["missing_segments_near"]))
    parts["rsrz"] = (1 - len(pk["rsrz_outliers"]) / pk["rsrz_known"]) if pk.get("rsrz_known") else None
    parts["mutations"] = max(0.0, 1 - 0.5 * len(pk.get("engineered_mutations", []))) if pk else None
    parts["altlocs"] = (1 - len(pk.get("altloc_residues", [])) / n) if n else None
    parts["rfree"] = anchor_score(cand.get("rfree"), sc.pocket.rfree_anchors)
    parts["clashscore"] = anchor_score(cand.get("clashscore"), sc.pocket.clashscore_anchors)
    for k, v in parts.items():
        if v is None:
            missing.append(f"pocket.{k}")
    pocket = sum(sc.pocket.weights[k] * (v or 0.0) for k, v in parts.items())
    comp["pocket"] = parts
    # --- ligand completeness & binding relevance
    pb = entry.get("primary_binder") or {}
    factor = cfg.ligands.ligand_class_factors.get(pb.get("ligand_class"), 0.0) if pb else 0.0
    if pb.get("kind") == "polypeptide":
        ligand = factor
        comp["ligand"] = {"class": pb["ligand_class"], "class_factor": factor,
                          "note": "polypeptide: RSCC/completeness not scored"}
    elif pb:
        lg = primary_ligand(entry)
        lparts = {"rscc": anchor_score(lg.get("rscc"), sc.ligand.rscc_anchors),
                  "completeness": lg.get("completeness"),
                  "occupancy": anchor_score(lg.get("mean_occupancy"), sc.ligand.occupancy_anchors)}
        for k, v in lparts.items():
            if v is None:
                missing.append(f"ligand.{k}")
        if pb.get("ligand_class") == "fragment_like":
            factor = cfg.ligands.ligand_class_factors["covalent_small_molecule" if lg.get("covalent")
                                                      else "small_molecule"]
        ligand = factor * sum(sc.ligand.weights[k] * (v or 0.0) for k, v in lparts.items())
        comp["ligand"] = {**lparts, "class": pb["ligand_class"], "class_factor": factor}
    else:
        ligand = 0.0
        comp["ligand"] = {"class": None}
    # --- affinity
    aff_cls = (ev or {}).get("affinity_class", "missing")
    affinity = getattr(sc.affinity, aff_cls, 0.0)
    if aff_cls == "missing":
        missing.append("affinity")
    comp["affinity"] = {"class": aff_cls, "summary": (ev or {}).get("affinity_summary")}
    # --- drug status
    drug_ev = (ev or {}).get("drug") or {}
    status = drug_ev.get("status", "other")
    relevant = drug_ev.get("relevant_to_target", True)
    drug = sc.drug.get(status, 0.0) if relevant else 0.0
    comp["drug"] = {"status": status, "relevant_to_target": relevant}
    # --- resolution
    resolution = anchor_score(cand.get("resolution"), sc.resolution_anchors)
    if resolution is None:
        missing.append("resolution")
    comp["resolution"] = {"resolution_A": cand.get("resolution")}
    scores = {"pocket": pocket, "ligand": ligand, "affinity": affinity, "drug": drug, "resolution": resolution or 0.0}
    return {k: round(v, 4) for k, v in scores.items()}, comp, missing


def total_score(scores: dict[str, float], weights: dict[str, float]) -> float:
    return round(sum(weights[k] * scores[k] for k in SUBSCORES), 4)


def rank(rows: list[dict], weights: dict[str, float]) -> list[str]:
    """Deterministic ranking: total score desc, then resolution asc, then PDB id."""
    return [r["pdb_id"] for r in sorted(
        rows, key=lambda r: (-total_score(r["scores"], weights), r.get("resolution") or 99, r["pdb_id"]))]


def kendall_tau(a: list[str], b: list[str]) -> float | None:
    if len(a) < 2:
        return None
    pos = {x: i for i, x in enumerate(b)}
    conc = disc = 0
    for i in range(len(a)):
        for j in range(i + 1, len(a)):
            s = pos[a[i]] - pos[a[j]]
            conc += s < 0
            disc += s > 0
    n = conc + disc
    return (conc - disc) / n if n else None


def robustness(rows: list[dict], weights: dict[str, float], rob) -> dict[str, Any]:
    """Ranking stability under one-at-a-time and Dirichlet-sampled weight changes (fixed seed)."""
    if not rows:
        return {}
    base = rank(rows, weights)
    out: dict[str, Any] = {"baseline_top": base[0], "one_at_a_time": [], "dirichlet": {}}
    for k in SUBSCORES:
        for f in rob.one_at_a_time_factors:
            w = dict(weights)
            w[k] *= f
            s = sum(w.values())
            w = {kk: v / s for kk, v in w.items()}
            r = rank(rows, w)
            out["one_at_a_time"].append({"weight": k, "factor": f, "top": r[0], "top_changed": r[0] != base[0],
                                         "kendall_tau": kendall_tau(base, r)})
    rng = np.random.default_rng(rob.seed)
    alpha = np.array([weights[k] for k in SUBSCORES]) * rob.dirichlet_concentration
    top_counts: dict[str, int] = {}
    rank_sums = {r["pdb_id"]: 0.0 for r in rows}
    taus = []
    for _ in range(rob.dirichlet_samples):
        w = dict(zip(SUBSCORES, rng.dirichlet(alpha)))
        r = rank(rows, w)
        top_counts[r[0]] = top_counts.get(r[0], 0) + 1
        for i, pid in enumerate(r):
            rank_sums[pid] += i + 1
        t = kendall_tau(base, r)
        if t is not None:
            taus.append(t)
    n = rob.dirichlet_samples
    out["dirichlet"] = {
        "samples": n, "seed": rob.seed, "concentration": rob.dirichlet_concentration,
        "top1_frequency": {k: round(v / n, 4) for k, v in sorted(top_counts.items(), key=lambda kv: -kv[1])},
        "mean_rank": {k: round(v / n, 2) for k, v in rank_sums.items()},
        "mean_kendall_tau": round(float(np.mean(taus)), 4) if taus else None,
    }
    freq = out["dirichlet"]["top1_frequency"].get(base[0], 0.0)
    out["baseline_top1_frequency"] = freq
    out["unstable"] = freq < rob.unstable_top1_fraction
    return out


# =========================================================================== per-target selection


def build_row(target_id: str, entry: dict, cand: dict, evidence: dict, cfg, overrides: list[dict],
              entities: dict[str, dict]) -> dict:
    is_em = (cand.get("method") or "").upper() == "EM"
    ev = binder_evidence(entry, evidence) if "error" not in entry else None
    ok, reasons, flags = eligibility(target_id, entry, cand, ev, cfg, overrides, is_em)
    ch = primary_chain(entry) or {}
    acc = ch.get("accession") or next((p["uniprot"][0] for p in cand["polymers"] if p["is_target"]), None)
    scores, comp, missing = subscores(entry, cand, ev, cfg) if "error" not in entry else ({k: 0.0 for k in SUBSCORES}, {}, [])
    pb = entry.get("primary_binder") or {}
    lg = primary_ligand(entry) if "error" not in entry else None
    pp = None
    if pb.get("kind") == "polypeptide":
        pp = next(p for p in entry["polypeptide_partners"] if f"{p['chain']}:polypeptide" == pb["key"])
    drug = (ev or {}).get("drug") or {}
    return {
        "pdb_id": entry["pdb_id"], "accession": acc, "species": entities.get(acc, {}).get("organism"),
        "species_exception": entities.get(acc, {}).get("species_exception", False),
        "method": cand.get("method"), "resolution": cand.get("resolution"), "rfree": cand.get("rfree"),
        "clashscore": cand.get("clashscore"), "percent_rsrz_outliers": cand.get("percent_rsrz_outliers"),
        "title": cand.get("title"), "citation": cand.get("citation"), "release_date": cand.get("release_date"),
        "revision": cand.get("revision"), "eligible": ok, "reasons": reasons, "flags": flags,
        "scores": scores, "components": comp, "missing_inputs": missing,
        "total": total_score(scores, cfg.scoring.weights),
        "chain": ch.get("chain"), "member_chains": ch.get("member_chains"),
        "triad": {k: (ch.get("triad") or {}).get(k) for k in ("his", "asp", "ser", "his_ne2_ser_og", "his_nd1_asp_od",
                                                              "geometry_ok", "notes")},
        "activation": ch.get("activation"), "sp_identity": ch.get("sp_identity"), "sp_coverage": ch.get("sp_coverage"),
        "mutations": ch.get("mutations", []),
        "binder": {
            "kind": pb.get("kind"), "class": pb.get("ligand_class"), "key": pb.get("key"),
            "comp_id": (lg or {}).get("ccd", {}).get("comp_id"), "name": (lg or {}).get("ccd", {}).get("name")
            if lg else (pp or {}).get("description"),
            "inchikey": (lg or {}).get("ccd", {}).get("inchikey"), "smiles": (lg or {}).get("ccd", {}).get("smiles_stereo"),
            "formula": (lg or {}).get("ccd", {}).get("formula"), "mw": (lg or {}).get("ccd", {}).get("formula_weight"),
            "heavy_atoms": (lg or {}).get("n_heavy_modelled"), "heavy_atoms_expected": (lg or {}).get("n_heavy_expected"),
            "completeness": (lg or {}).get("completeness"), "occupancy": (lg or {}).get("mean_occupancy"),
            "altlocs": (lg or {}).get("altlocs"), "covalent": (lg or {}).get("covalent"),
            "covalent_links": (lg or {}).get("covalent_links"), "rscc": (lg or {}).get("rscc"),
            "rsr": (lg or {}).get("rsr"), "q_score": (lg or {}).get("q_score"),
            "stereo_check": (lg or {}).get("stereo_check", {}).get("status"),
            "min_dist_ser_og": (lg or pp or {}).get("min_dist_ser_og"),
            "residues": (lg or {}).get("residues") or ([f"chain {pp['chain']}"] if pp else []),
            "polypeptide_length": (pp or {}).get("length"), "polypeptide_contact": (pp or {}).get("closest_residue"),
            "class_reasons": (lg or {}).get("class_reasons", []),
        },
        "other_active_site_binders": [b["key"] for b in entry.get("active_site_binders", [])[1:]],
        "drug_status": drug.get("status"), "drug_name": drug.get("name"), "drug_flags": drug.get("flags", []),
        "drug_relevant": drug.get("relevant_to_target"),
        "drug_evidence": drug.get("evidence", []),
        "affinity_class": (ev or {}).get("affinity_class", "missing"), "affinity_summary": (ev or {}).get("affinity_summary"),
        "pocket": entry.get("pocket"),
    }


def select_target(target, resolved_target: dict, candidates: list[dict], pre: list[dict], annotations: list[dict],
                  evidence: dict, cfg, overrides: list[dict]) -> dict[str, Any]:
    cands = {c["pdb_id"]: c for c in candidates}
    entities = {e["accession"]: e for e in resolved_target["entities"]}
    rows = [build_row(target.id, a, cands[a["pdb_id"]], evidence, cfg, overrides, entities) for a in annotations]
    groups: dict[str, dict] = {}
    for acc in [e.accession for e in target.entities]:
        grp_rows = [r for r in rows if r["accession"] == acc]
        elig = [r for r in grp_rows if r["eligible"]]
        order = rank(elig, cfg.scoring.weights)
        for i, pid in enumerate(order):
            next(r for r in elig if r["pdb_id"] == pid)["rank"] = i + 1
        rob = robustness(elig, cfg.scoring.weights, cfg.robustness) if elig else {}
        shortlist = order[: cfg.shortlist.keep]
        groups[acc] = {
            "accession": acc, "species": entities[acc]["organism"], "role": entities[acc].get("role"),
            "n_search_hits": sum(1 for p in pre if p["accession"] == acc),
            "n_prescreen_pass": sum(1 for p in pre if p["accession"] == acc and p["passes"]),
            "n_tier_b": len(grp_rows), "n_eligible": len(elig), "ranking": order, "shortlist": shortlist,
            "shortlist_below_minimum": len(shortlist) < cfg.shortlist.min_keep,
            "selected": order[0] if order else None, "robustness": rob,
        }
    entity_pending = target.entity_decision == "pending_review"
    non_empty = [g for g in groups.values() if g["selected"]]
    if entity_pending:
        status = "pending_entity_decision" if non_empty else "no_eligible_candidate"
        selected = None
    else:
        g = groups[target.entities[0].accession]
        selected = g["selected"]
        status = "proposed" if selected else "no_eligible_candidate"
    return {"target": target.id, "name": target.name, "active_form": target.active_form,
            "entity_decision": target.entity_decision, "status": status, "selected": selected,
            "groups": groups, "rows": rows,
            "prescreen_rejected": [p for p in pre if not p["passes"]],
            "manual_review_flags": target.manual_review_flags}
