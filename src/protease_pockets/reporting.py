"""Phase 1 outputs: CSV tables, selected_structures.yaml and the Markdown selection report.

The report separates observations (data from databases and coordinates) from interpretation; generated
reasoning text is derived only from the recorded eligibility decisions and score breakdowns.
"""

from __future__ import annotations

import csv
import io
from pathlib import Path
from typing import Any

import yaml

from . import __version__

RCSB = "https://www.rcsb.org/structure/{}"
DOI = "https://doi.org/{}"
PUBMED = "https://pubmed.ncbi.nlm.nih.gov/{}/"
SECTION_TITLES = [
    "Biological relevance of the selected structure",
    "PDB ID and experimental method",
    "Resolution and local pocket quality",
    "Co-crystallized ligand",
    "Drug classification",
    "Experimental binding-affinity evidence",
    "Structural limitations",
    "Reasons for selection",
    "Reasons for rejecting alternative candidates",
    "Relevant scientific references",
]


def _fmt(v: Any, nd: int = 2) -> str:
    if v is None or v == "":
        return "—"
    if isinstance(v, float):
        return f"{v:.{nd}f}"
    return str(v)


def pdb_link(pid: str | None) -> str:
    return f"[{pid}]({RCSB.format(pid)})" if pid else "—"


def cite_links(c: dict | None) -> str:
    if not c:
        return "—"
    bits = []
    if c.get("doi"):
        bits.append(f"[doi:{c['doi']}]({DOI.format(c['doi'])})")
    if c.get("pmid"):
        bits.append(f"[PMID {c['pmid']}]({PUBMED.format(c['pmid'])})")
    return ", ".join(bits) or "—"


def _md_escape(s: Any) -> str:
    return str(s).replace("|", "\\|").replace("\n", " ") if s is not None else "—"


# --------------------------------------------------------------------------- CSV


def _write_csv(path: Path, rows: list[dict], fields: list[str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    for r in rows:
        w.writerow({k: ("; ".join(map(str, v)) if isinstance(v, (list, tuple)) else v) for k, v in r.items()})
    path.write_text(buf.getvalue())
    return path


def candidate_rows(sel: dict, candidates: list[dict], pre: list[dict]) -> list[dict]:
    rows_by_id = {r["pdb_id"]: r for r in sel["rows"]}
    pre_by_id = {p["pdb_id"]: p for p in pre}
    out = []
    for c in sorted(candidates, key=lambda c: c["pdb_id"]):
        p = pre_by_id.get(c["pdb_id"], {})
        r = rows_by_id.get(c["pdb_id"])
        out.append({
            "target": sel["target"], "accession": p.get("accession"), "pdb_id": c["pdb_id"], "method": c.get("method"),
            "resolution_A": c.get("resolution"), "rfree": c.get("rfree"), "release_date": c.get("release_date"),
            "title": c.get("title"), "prescreen_pass": p.get("passes"), "prescreen_reasons": p.get("reasons", []),
            "tier_b": r is not None, "eligible": r["eligible"] if r else None,
            "ineligibility_reasons": r["reasons"] if r else [], "rank": r.get("rank") if r else None,
            "total_score": r["total"] if r and r["eligible"] else None,
            "primary_binder": (r["binder"]["comp_id"] or r["binder"]["key"]) if r else None,
            "binder_class": r["binder"]["class"] if r else None, "doi": (c.get("citation") or {}).get("doi"),
        })
    return out


CANDIDATE_FIELDS = ["target", "accession", "pdb_id", "method", "resolution_A", "rfree", "release_date", "title",
                    "prescreen_pass", "prescreen_reasons", "tier_b", "eligible", "ineligibility_reasons", "rank",
                    "total_score", "primary_binder", "binder_class", "doi"]


def ranking_rows(sel: dict, weights: dict[str, float]) -> list[dict]:
    out = []
    for r in sorted(sel["rows"], key=lambda r: (r["accession"] or "", not r["eligible"], r.get("rank") or 999, r["pdb_id"])):
        g = sel["groups"].get(r["accession"], {})
        rob = g.get("robustness", {}).get("dirichlet", {})
        comp = r["components"]
        row = {
            "target": sel["target"], "accession": r["accession"], "pdb_id": r["pdb_id"], "eligible": r["eligible"],
            "rank": r.get("rank"), "total_score": r["total"] if r["eligible"] else None,
            "binder": r["binder"]["comp_id"] or r["binder"]["key"], "binder_class": r["binder"]["class"],
            "resolution_A": r["resolution"], "affinity_class": r["affinity_class"], "drug_status": r["drug_status"],
            "ineligibility_reasons": r["reasons"], "flags": r["flags"], "missing_inputs": r["missing_inputs"],
            "dirichlet_top1_frequency": rob.get("top1_frequency", {}).get(r["pdb_id"]),
            "dirichlet_mean_rank": rob.get("mean_rank", {}).get(r["pdb_id"]),
        }
        for k, v in r["scores"].items():
            row[f"score_{k}"] = v
            row[f"weighted_{k}"] = round(v * weights[k], 4)
        for k, v in (comp.get("pocket") or {}).items():
            row[f"pocket_{k}"] = None if v is None else round(v, 4)
        for k in ("rscc", "completeness", "occupancy", "class_factor"):
            v = (comp.get("ligand") or {}).get(k)
            row[f"ligand_{k}"] = None if v is None else round(v, 4)
        out.append(row)
    return out


RANKING_FIELDS = ["target", "accession", "pdb_id", "eligible", "rank", "total_score",
                  "score_pocket", "score_ligand", "score_affinity", "score_drug", "score_resolution",
                  "weighted_pocket", "weighted_ligand", "weighted_affinity", "weighted_drug", "weighted_resolution",
                  "pocket_completeness", "pocket_rsrz", "pocket_mutations", "pocket_altlocs", "pocket_rfree",
                  "pocket_clashscore", "ligand_rscc", "ligand_completeness", "ligand_occupancy", "ligand_class_factor",
                  "binder", "binder_class", "resolution_A", "affinity_class", "drug_status", "dirichlet_top1_frequency",
                  "dirichlet_mean_rank", "ineligibility_reasons", "flags", "missing_inputs"]


def affinity_rows(target: str, evidence: dict) -> list[dict]:
    out = []
    for key, lig in sorted(evidence.get("ligands", {}).items()):
        for a in lig["affinities"]:
            out.append({"target": target, "ligand": ",".join(lig["comp_ids"]), "ligand_name": lig.get("name"),
                        "inchikey": lig.get("inchikey"), "pdb_ids": lig["pdb_ids"], **{
                            k: a.get(k) for k in ("target_accession", "species", "measurement", "relation", "value",
                                                  "unit", "value_nM", "assay", "conditions", "source",
                                                  "identity_match", "confidence", "reference_doi", "reference_pmid",
                                                  "database_record", "notes")}})
        if not lig["affinities"]:
            out.append({"target": target, "ligand": ",".join(lig["comp_ids"]), "ligand_name": lig.get("name"),
                        "inchikey": lig.get("inchikey"), "pdb_ids": lig["pdb_ids"], "measurement": "MISSING",
                        "notes": ["no experimental affinity found in RCSB, ChEMBL, BindingDB or curated literature"]})
    for key, p in sorted(evidence.get("polypeptides", {}).items()):
        base = {"target": target, "ligand": f"{p['pdb_id']} chain {p['chain']}", "ligand_name": p.get("description"),
                "pdb_ids": [p["pdb_id"]]}
        for a in p["affinities"]:
            out.append({**base, **{k: a.get(k) for k in ("target_accession", "species", "measurement", "relation",
                                                          "value", "unit", "value_nM", "assay", "conditions", "source",
                                                          "identity_match", "confidence", "reference_doi",
                                                          "reference_pmid", "database_record", "notes")}})
        if not p["affinities"]:
            out.append({**base, "measurement": "MISSING", "notes": ["no curated literature value"]})
    return out


AFFINITY_FIELDS = ["target", "ligand", "ligand_name", "inchikey", "pdb_ids", "target_accession", "species",
                   "measurement", "relation", "value", "unit", "value_nM", "assay", "conditions", "source",
                   "identity_match", "confidence", "reference_doi", "reference_pmid", "database_record", "notes"]


def drug_rows(target: str, evidence: dict) -> list[dict]:
    out = []
    items = [(",".join(l["comp_ids"]), l.get("name"), l.get("inchikey"), l["pdb_ids"], l["drug"])
             for l in evidence.get("ligands", {}).values()]
    items += [(f"{p['pdb_id']}:{p['chain']}", p.get("description"), None, [p["pdb_id"]], p["drug"])
              for p in evidence.get("polypeptides", {}).values()]
    for comp, name, key, pdbs, d in sorted(items, key=lambda x: x[0]):
        out.append({"target": target, "ligand": comp, "ligand_name": name, "inchikey": key, "pdb_ids": pdbs,
                    "status": d["status"], "relevant_to_target": d.get("relevant_to_target"),
                    "relevance_evidence": d.get("relevance_evidence", []), "drug_name": d.get("name"),
                    "chembl_id": d.get("chembl_id"),
                    "chembl_max_phase": d.get("chembl_max_phase"), "first_approval": d.get("first_approval"),
                    "withdrawn": d.get("withdrawn"), "identity_match": d.get("identity_match"),
                    "evidence_urls": [e["url"] for e in d.get("evidence", []) if e.get("url")],
                    "evidence_details": [f"{e['source']}: {e['detail']}" for e in d.get("evidence", [])],
                    "flags": d.get("flags", []), "verified_at": d.get("verified_at")})
    return out


DRUG_FIELDS = ["target", "ligand", "ligand_name", "inchikey", "pdb_ids", "status", "relevant_to_target",
               "relevance_evidence", "drug_name", "chembl_id",
               "chembl_max_phase", "first_approval", "withdrawn", "identity_match", "evidence_urls",
               "evidence_details", "flags", "verified_at"]


# --------------------------------------------------------------------------- YAML


def selected_yaml(selections: list[dict], snapshot: dict) -> dict:
    out = {"generated_from_snapshot": snapshot.get("report_basis"), "protease_pockets_version": __version__,
           "review_status": "pending",
           "note": "Proposed selection (Milestone 1). Not final until approved in config/curation/selection_review.yaml.",
           "data_snapshot": snapshot, "targets": {}}
    for sel in selections:
        entities = {}
        for acc, g in sel["groups"].items():
            row = next((r for r in sel["rows"] if r["pdb_id"] == g["selected"]), None)
            entities[acc] = {
                "species": g["species"], "selected": _selected_entry(row) if row else None,
                "shortlist": g["shortlist"], "n_eligible": g["n_eligible"],
                "robustness_top1_frequency": g.get("robustness", {}).get("baseline_top1_frequency"),
                "ranking_unstable": g.get("robustness", {}).get("unstable"),
            }
        out["targets"][sel["target"]] = {
            "name": sel["name"], "active_form": sel["active_form"], "status": sel["status"],
            "review_status": "pending", "selected_pdb_id": sel["selected"], "entities": entities,
            "manual_review_flags": sel["manual_review_flags"],
        }
    return out


def _selected_entry(r: dict) -> dict:
    b = r["binder"]
    return {"pdb_id": r["pdb_id"], "url": RCSB.format(r["pdb_id"]), "method": r["method"],
            "resolution_A": r["resolution"], "catalytic_chain": r["chain"], "unit_chains": r["member_chains"],
            "catalytic_triad": {k: (r["triad"].get(k) or {}).get("residue") for k in ("his", "asp", "ser")},
            "ligand": {"class": b["class"], "comp_id": b["comp_id"], "name": b["name"], "inchikey": b["inchikey"],
                       "residues": b["residues"], "covalent": b["covalent"]},
            "drug_status": r["drug_status"], "affinity_class": r["affinity_class"], "total_score": r["total"],
            "flags": r["flags"], "missing_inputs": r["missing_inputs"]}


# --------------------------------------------------------------------------- Markdown


def _target_section(i: int, sel: dict, evidence: dict, weights: dict[str, float]) -> list[str]:
    L = [f"## {i}. {sel['name']} ({sel['target']})", ""]
    L.append(f"**Intended active form:** {sel['active_form']}  ")
    status_txt = {"proposed": "proposed (pending curation review)",
                  "pending_entity_decision": "candidates ranked per entity — **entity choice pending at review** "
                                             "(user decision D2)",
                  "no_eligible_candidate": "**no eligible candidate**"}[sel["status"]]
    L.append(f"**Status:** {status_txt}")
    L.append("")
    for acc, g in sel["groups"].items():
        if len(sel["groups"]) > 1:
            L += [f"### Entity {acc} ({g['species']}, {g['role']})", ""]
        L += _entity_block(sel, acc, g, evidence, weights)
    return L


def _entity_block(sel: dict, acc: str, g: dict, evidence: dict, weights: dict[str, float]) -> list[str]:
    rows = [r for r in sel["rows"] if r["accession"] == acc]
    r = next((x for x in rows if x["pdb_id"] == g["selected"]), None)
    L = [f"Search: {g['n_search_hits']} RCSB entries for {acc}; {g['n_prescreen_pass']} passed the metadata "
         f"pre-screen; {g['n_tier_b']} analysed at structure level; **{g['n_eligible']} eligible**.", ""]
    if r is None:
        L += ["**No candidate satisfies the hard eligibility criteria.** Best documented alternatives "
              "(all ineligible) and the reasons:", ""]
        L += _rejected_table(rows, limit=8)
        if not rows:
            L.append("- no entry reached structure-level analysis (see pre-screen reasons in candidate_structures.csv)")
        L.append("")
        return L
    b = r["binder"]
    act = r["activation"] or {}
    tri = r["triad"]
    n = 0

    def h(k):
        nonlocal n
        n += 1
        return f"#### {k}. {SECTION_TITLES[k - 1]}"

    # 1 biological relevance
    L += [h(1), "",
          f"- Observation: catalytic unit chain(s) {', '.join(r['member_chains'] or [r['chain']])} map to UniProt "
          f"{acc} ({r['species']}); catalytic-domain sequence identity {_fmt(r['sp_identity'])}, Peptidase S1 domain "
          f"coverage {_fmt(r['sp_coverage'])}.",
          f"- Catalytic triad: His {(tri.get('his') or {}).get('residue')}, Asp {(tri.get('asp') or {}).get('residue')}, "
          f"Ser {(tri.get('ser') or {}).get('residue')}; His NE2–Ser OG {_fmt(tri.get('his_ne2_ser_og'))} Å, "
          f"His ND1–Asp OD {_fmt(tri.get('his_nd1_asp_od'))} Å.",
          f"- Activation state: **{act.get('state')}** — {'; '.join(act.get('evidence', []))}.",
          ]
    if r["species_exception"]:
        L.append("- **Species exception:** non-human entity (user decision D2: ranked separately, chosen at review).")
    for note in tri.get("notes") or []:
        L.append(f"- Note: {note}.")
    L.append("")
    # 2 PDB and method
    L += [h(2), "", f"- {pdb_link(r['pdb_id'])} — {r['method']}; released {r['release_date']}, "
                    f"revision {r['revision']}.", f"- Title: {r['title']}", ""]
    # 3 resolution and pocket
    pk = r["pocket"] or {}
    L += [h(3), "",
          f"- Resolution {_fmt(r['resolution'])} Å; Rfree {_fmt(r['rfree'], 3)}; clashscore {_fmt(r['clashscore'])}; "
          f"RSRZ outliers (whole entry) {_fmt(r['percent_rsrz_outliers'])} %.",
          f"- Local pocket ({pk.get('n_residues')} residues within the configured radius of the ligand): side-chain "
          f"completeness {_fmt(pk.get('completeness'))}; residues with alternate conformations "
          f"{len(pk.get('altloc_residues', []))}; RSRZ > 2 in pocket {len(pk.get('rsrz_outliers', []))} of "
          f"{pk.get('rsrz_known')}; engineered mutations in pocket {len(pk.get('engineered_mutations', []))}; "
          f"unmodelled segments near the pocket {len(pk.get('missing_segments_near', []))}.", ""]
    # 4 ligand
    L += [h(4), ""]
    if b["kind"] == "polypeptide":
        L += [f"- Class: **{b['class']}** — {b['name']} (chain {', '.join(b['residues'])}, {b['polypeptide_length']} "
              f"residues); closest residue to Ser OG: {b['polypeptide_contact']} ({_fmt(b['min_dist_ser_og'])} Å)."]
    else:
        L += [f"- **{b['comp_id']}** — {b['name']}; {b['formula']}, {_fmt(b['mw'], 1)} Da; InChIKey `{b['inchikey']}`",
              f"- SMILES: `{b['smiles']}`",
              f"- Residue(s) {', '.join(b['residues'])}; heavy atoms modelled {b['heavy_atoms']} of "
              f"{b['heavy_atoms_expected']} (completeness {_fmt(b['completeness'])}); mean occupancy "
              f"{_fmt(b['occupancy'])}; alternate conformations: {', '.join(b['altlocs'] or []) or 'none'}.",
              f"- Class: **{b['class']}**; covalent: {'yes — ' + ', '.join(l['protein_residue'] + ' ' + l['protein_atom'] for l in b['covalent_links']) if b['covalent'] else 'no'}; "
              f"RSCC {_fmt(b['rscc'])}, RSR {_fmt(b['rsr'])}; closest heavy atom to Ser OG {_fmt(b['min_dist_ser_og'])} Å.",
              f"- Modelled chemistry vs CCD (RDKit, bond orders from the CCD template): {b['stereo_check']}."]
    if r["other_active_site_binders"]:
        L.append(f"- Other binders in the catalytic region: {', '.join(r['other_active_site_binders'])}.")
    L.append("")
    # 5 drug classification
    L += [h(5), "", f"- Status: **{r['drug_status']}**" + (f" ({r['drug_name']})" if r["drug_name"] else "") + "."]
    if r.get("drug_relevant") is False:
        L.append("- **Not a drug for this protease** — the status refers to another target; it earns no "
                 "drug-development credit in the score.")
    for e in r["drug_evidence"][:6]:
        L.append(f"- {e['source']}: [{_md_escape(e['detail'])}]({e['url']})" if e.get("url") else f"- {e['source']}: {e['detail']}")
    for f in r["drug_flags"]:
        L.append(f"- Flag: {f}")
    L.append("")
    # 6 affinity
    L += [h(6), ""]
    ev = _binder_evidence(r, evidence)
    recs = (ev or {}).get("affinities", [])
    if not recs:
        L += ["- **Missing:** no experimental Ki/Kd/IC50 found for this exact ligand and target in RCSB, ChEMBL, "
              "BindingDB or the curated literature file. No value is estimated.", ""]
    else:
        L += [f"- Best evidence class: **{r['affinity_class']}**.", "",
              "| Measurement | Value | Species | Assay / conditions | Source | Match | Confidence | Reference |",
              "|---|---|---|---|---|---|---|---|"]
        for a in sorted(recs, key=lambda a: (a["confidence"] != "direct", a["measurement"], a.get("value_nM") or 1e30))[:10]:
            ref = cite_links({"doi": a.get("reference_doi"), "pmid": a.get("reference_pmid")})
            if ref == "—" and a.get("database_record"):
                ref = f"[record]({a['database_record']})"
            val = f"{'' if a['relation'] == '=' else a['relation']}{_fmt(a['value'], 3)} {a['unit'] or ''}"
            L.append(f"| {a['measurement']} | {val} | {_fmt(a.get('species'))} | "
                     f"{_md_escape((a.get('assay') or '')[:90]) or '—'} {_md_escape(a.get('conditions') or '')} | "
                     f"{a['source']} | {a['identity_match']} | {a['confidence']} | {ref} |")
        if len(recs) > 10:
            L.append(f"\n{len(recs) - 10} further records in `ligand_affinities.csv`.")
        L.append("")
    # 7 limitations
    L += [h(7), ""]
    lim = list(r["flags"]) + [f"missing input scored as 0: {m}" for m in r["missing_inputs"]]
    if r["mutations"]:
        L.append("- Engineered/variant positions vs UniProt: " + ", ".join(
            f"{m['wild_type']}{m['uniprot_pos']}{m['observed']} ({m['residue']})" for m in r["mutations"][:12]))
    L += [f"- {x}" for x in lim] or ["- none recorded beyond the items above"]
    for text, n, tot in _systematic_flags(rows):
        L.append(f"- **Systematic for this target:** {text} — in {n} of {tot} eligible candidates, so it is a "
                 "property of the available structures rather than of this entry.")
    if g.get("shortlist_below_minimum"):
        L.append(f"- Fewer than the required minimum of eligible candidates ({len(g['shortlist'])}); "
                 "no candidates were added to reach the number.")
    L.append("")
    # 8 reasons for selection
    rob = g.get("robustness", {})
    L += [h(8), "", "| Criterion | Weight | Sub-score | Contribution |", "|---|---|---|---|"]
    for k, w in weights.items():
        L.append(f"| {k} | {w:.2f} | {r['scores'][k]:.3f} | {r['scores'][k] * w:.3f} |")
    L += [f"| **total** | | | **{r['total']:.3f}** |", "",
          f"- Rank 1 of {g['n_eligible']} eligible candidates for {acc}.",
          f"- Robustness: top-1 in {_fmt((rob.get('baseline_top1_frequency') or 0) * 100, 1)} % of "
          f"{rob.get('dirichlet', {}).get('samples')} Dirichlet weight samples; mean Kendall τ "
          f"{_fmt(rob.get('dirichlet', {}).get('mean_kendall_tau'))}; one-at-a-time ±50 % changes alter the top "
          f"candidate in {sum(o['top_changed'] for o in rob.get('one_at_a_time', []))} of "
          f"{len(rob.get('one_at_a_time', []))} cases." + (" **Ranking flagged as unstable.**" if rob.get("unstable") else ""),
          "- Interpretation: selected because it passes every hard criterion and has the highest weighted score; "
          "see section 9 for the trade-offs against the alternatives.", ""]
    # 9 alternatives
    L += [h(9), ""]
    others = [x for x in rows if x["eligible"] and x["pdb_id"] != r["pdb_id"]]
    others.sort(key=lambda x: x.get("rank") or 999)
    if others:
        L += ["Eligible alternatives (shortlist first):", "",
              "| Rank | PDB | Res (Å) | Ligand (class) | Drug | Affinity | Total | Main differences vs selected |",
              "|---|---|---|---|---|---|---|---|"]
        for x in others[:8]:
            L.append(f"| {x.get('rank')} | {pdb_link(x['pdb_id'])} | {_fmt(x['resolution'])} | "
                     f"{x['binder']['comp_id'] or 'polypeptide'} ({x['binder']['class']}) | {x['drug_status']} | "
                     f"{x['affinity_class']} | {x['total']:.3f} | {_differences(r, x, weights)} |")
        L.append("")
    rejected = [x for x in rows if not x["eligible"]]
    if rejected:
        L += [f"Ineligible after structure-level checks ({len(rejected)}):", ""]
        L += _rejected_table(rejected, limit=10)
        L.append("")
    L += [f"Pre-screen rejections (metadata only) are listed with reasons in `candidate_structures.csv`.", ""]
    # 10 references
    L += [h(10), "", f"- Primary citation of {r['pdb_id']}: {_md_escape((r['citation'] or {}).get('title'))} "
                     f"*{(r['citation'] or {}).get('journal')}* {(r['citation'] or {}).get('year')} — {cite_links(r['citation'])}"]
    refs = sorted({(a.get("reference_doi"), a.get("reference_pmid")) for a in recs
                   if a.get("reference_doi") or a.get("reference_pmid")})
    for d, p in refs[:8]:
        L.append(f"- Affinity reference: {cite_links({'doi': d, 'pmid': p})}")
    L.append("")
    return L


def _systematic_flags(rows: list[dict], threshold: float = 0.8) -> list[tuple[str, int, int]]:
    """Flags shared by most eligible candidates of an entity (e.g. factor D's self-inhibited triad)."""
    elig = [r for r in rows if r["eligible"]]
    if len(elig) < 3:
        return []
    counts: dict[str, int] = {}
    for r in elig:
        for f in set(r["flags"]):
            if not f.startswith("override"):
                counts[f] = counts.get(f, 0) + 1
    return [(f, n, len(elig)) for f, n in sorted(counts.items()) if n / len(elig) >= threshold]


def _binder_evidence(r: dict, evidence: dict) -> dict | None:
    if r["binder"]["kind"] == "polypeptide":
        return evidence.get("polypeptides", {}).get(f"{r['pdb_id']}:{r['binder']['key'].split(':')[0]}")
    key = r["binder"]["inchikey"] or f"CCD:{r['binder']['comp_id']}"
    return evidence.get("ligands", {}).get(key)


def _differences(sel: dict, alt: dict, weights: dict[str, float]) -> str:
    diffs = []
    for k, w in weights.items():
        d = (alt["scores"][k] - sel["scores"][k]) * w
        if abs(d) >= 0.01:
            diffs.append((d, k))
    diffs.sort()
    return ", ".join(f"{k} {d:+.3f}" for d, k in diffs[:4]) or "scores within 0.01 per criterion"


def _rejected_table(rows: list[dict], limit: int) -> list[str]:
    L = ["| PDB | Res (Å) | Binder | Reason(s) |", "|---|---|---|---|"]
    for x in sorted(rows, key=lambda x: (x["resolution"] or 99, x["pdb_id"]))[:limit]:
        L.append(f"| {pdb_link(x['pdb_id'])} | {_fmt(x['resolution'])} | {x['binder']['comp_id'] or x['binder']['key'] or '—'} | "
                 f"{_md_escape('; '.join(x['reasons']))} |")
    if len(rows) > limit:
        L.append(f"| … | | | {len(rows) - limit} more in `ranking_details.csv` |")
    return L


def comparison_table(selections: list[dict]) -> list[str]:
    L = ["| # | Target | Entity | Selected PDB | Method / res. (Å) | Ligand (class) | Drug status | Affinity evidence | "
         "Eligible | Top-1 robustness | Status | Missing / caveats |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for i, sel in enumerate(selections, 1):
        for acc, g in sel["groups"].items():
            r = next((x for x in sel["rows"] if x["pdb_id"] == g["selected"]), None)
            if r is None:
                if len(sel["groups"]) > 1 and g["n_tier_b"] == 0:
                    continue
                L.append(f"| {i} | {sel['name']} | {acc} | — | — | — | — | — | 0/{g['n_tier_b']} | — | "
                         f"{sel['status']} | no eligible candidate |")
                continue
            b = r["binder"]
            lig = f"{b['comp_id'] or b['name']} ({b['class']})"
            miss = [m for m in r["missing_inputs"] if not m.startswith("pocket.")] + \
                   (["affinity missing"] if r["affinity_class"] == "missing" else [])
            if r["species_exception"]:
                miss.append("non-human")
            rob = g.get("robustness", {}).get("baseline_top1_frequency")
            L.append(f"| {i} | {sel['name']} | {acc} | {pdb_link(r['pdb_id'])} | {r['method']} / {_fmt(r['resolution'])} | "
                     f"{_md_escape(lig)} | {r['drug_status']} | {r['affinity_class']} | {g['n_eligible']}/{g['n_tier_b']} | "
                     f"{_fmt((rob or 0) * 100, 0)} % | {sel['status']} | {_md_escape(', '.join(sorted(set(miss))) or '—')} |")
    return L


def render_report(selections: list[dict], evidence: dict[str, dict], weights: dict[str, float], snapshot: dict) -> str:
    L = ["# Structure selection report — Phase 1 (Milestone 1)", "",
         f"Generated by protease-pockets {__version__} from the data snapshot of {snapshot.get('report_basis')}.", "",
         "> **Status: PROPOSED — pending curation review.** No structure is final until it is approved in "
         "`config/curation/selection_review.yaml` and `protease-pockets validate-selection` passes. Batch preparation "
         "(Phase 3) must not start before that.", "",
         "## Data snapshot", ""]
    L += [f"- {k}: {v}" for k, v in snapshot.items()]
    L += ["", "## Method in brief", "",
          "1. RCSB Search API by UniProt accession (X-ray and cryo-EM); GraphQL metadata for every hit (Tier A).",
          "2. Metadata pre-screen (catalytic-domain coverage, resolution limit, presence of a candidate ligand); "
          "the best entries per entity are downloaded (Tier B, immutable, SHA256-checksummed).",
          "3. Structure-level checks: identity and isoform, catalytic triad geometry, activation state, ligand "
          "location, covalent links, completeness, density fit, pocket quality.",
          "4. Hard eligibility first; weighted score only among eligible candidates "
          f"({', '.join(f'{k} {w:.2f}' for k, w in weights.items())}); robustness by weight perturbation.",
          "5. Evidence: RCSB/ChEMBL/BindingDB/curated literature for affinity; ChEMBL + FDA/EMA + ClinicalTrials.gov "
          "for drug status. Full rules: README, step 1.", "",
          "## Overview", ""]
    L += comparison_table(selections)
    L.append("")
    for i, sel in enumerate(selections, 1):
        L += _target_section(i, sel, evidence.get(sel["target"], {}), weights)
    L += ["## Final comparison of the ten proteases", ""]
    L += comparison_table(selections)
    L += ["", "## Explicitly missing or unmet criteria", ""]
    for sel in selections:
        for acc, g in sel["groups"].items():
            r = next((x for x in sel["rows"] if x["pdb_id"] == g["selected"]), None)
            if r is None:
                if g["n_tier_b"] or len(sel["groups"]) == 1:
                    L.append(f"- **{sel['name']} ({acc})**: no eligible structure.")
                continue
            items = []
            if r["affinity_class"] == "missing":
                items.append("no experimental affinity for the exact ligand")
            elif r["affinity_class"] in ("qualified", "uncertain"):
                items.append(f"affinity evidence only {r['affinity_class']}")
            if r["drug_status"] in ("other", "experimental"):
                items.append(f"ligand is not an approved/clinical drug ({r['drug_status']})")
            if r["binder"]["class"] != "small_molecule":
                items.append(f"ligand class {r['binder']['class']}")
            if (r["resolution"] or 0) > 2.0:
                items.append(f"resolution {r['resolution']} Å above 2.0 Å")
            items += [f for f in r["flags"]]
            if g.get("shortlist_below_minimum"):
                items.append(f"only {len(g['shortlist'])} eligible candidate(s)")
            L.append(f"- **{sel['name']} ({acc}, {r['pdb_id']})**: " + ("; ".join(items) if items else "none"))
    L += ["", "## Open decisions for the curation review", ""]
    for sel in selections:
        if sel["status"] == "pending_entity_decision":
            L.append(f"- **{sel['name']}**: choose the entity ({', '.join(a for a, g in sel['groups'].items() if g['selected'])}).")
        for f in sel["manual_review_flags"]:
            L.append(f"- **{sel['name']}**: manual review flag `{f}`.")
        for acc, g in sel["groups"].items():
            if g.get("robustness", {}).get("unstable"):
                L.append(f"- **{sel['name']} ({acc})**: ranking unstable under weight changes — confirm the choice.")
    L.append("- All literature-curated values marked `needs_human_verification` must be checked against the source.")
    return "\n".join(L) + "\n"


def write_outputs(out_dir: Path, selections: list[dict], candidates: dict[str, list[dict]], pre: dict[str, list[dict]],
                  evidence: dict[str, dict], weights: dict[str, float], snapshot: dict) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    cand_rows, rank_rows, aff_rows, drug_r = [], [], [], []
    for sel in selections:
        t = sel["target"]
        cand_rows += candidate_rows(sel, candidates[t], pre[t])
        rank_rows += ranking_rows(sel, weights)
        aff_rows += affinity_rows(t, evidence.get(t, {}))
        drug_r += drug_rows(t, evidence.get(t, {}))
    paths.append(_write_csv(out_dir / "candidate_structures.csv", cand_rows, CANDIDATE_FIELDS))
    paths.append(_write_csv(out_dir / "ranking_details.csv", rank_rows, RANKING_FIELDS))
    paths.append(_write_csv(out_dir / "ligand_affinities.csv", aff_rows, AFFINITY_FIELDS))
    paths.append(_write_csv(out_dir / "drug_classification.csv", drug_r, DRUG_FIELDS))
    y = out_dir / "selected_structures.yaml"
    y.write_text(yaml.safe_dump(selected_yaml(selections, snapshot), sort_keys=False, allow_unicode=True, width=120))
    paths.append(y)
    md = out_dir / "structure_selection_report.md"
    md.write_text(render_report(selections, evidence, weights, snapshot))
    paths.append(md)
    return paths
