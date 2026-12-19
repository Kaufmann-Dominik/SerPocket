"""Phase 3 summary over all ten targets (Milestone 3 review document): validation, QC flags, exports, deviations."""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

from ..config import Settings, read_yaml
from ..provenance import read_json, utc_now, write_json
from .report_writer import _tbl

log = logging.getLogger(__name__)

KEYWORDS = ("removed", "override", "disulfide cut", "renamed", "outside the alignment", "renumbered to avoid", "Engineered")


def _deviations(run: dict, clean: dict) -> list[str]:
    out = [f"override {k}: {v}" for k, v in (run.get("overrides_applied") or {}).items()]
    out += [f"plan note: {n}" for n in run.get("plan_notes", [])]
    for line in clean.get("log", []):
        t = line.strip()
        if any(k in t for k in KEYWORDS) and not t.endswith(": 0") and " 0 outside the alignment" not in t \
                and "0 renumbered" not in t and not t.startswith("Engineered mutations / differences vs. UniProt: 0"):
            out.append(t)
    out += run.get("export", {}).get("deviations", [])
    return out


def _reviews(settings: Settings) -> dict[tuple[str, str], dict]:
    path = settings.config_dir / "curation" / "qc_review.yaml"
    rows = (read_yaml(path) or {}).get("reviews", []) if path.is_file() else []
    return {(r["target"], r["topic"]): r for r in rows}


def collect(settings: Settings, targets: list[str], label: str = "run1") -> list[dict[str, Any]]:
    rep = settings.reports_dir / "protein_preparation"
    rows = []
    reviews = _reviews(settings)
    for t in targets:
        if not (rep / f"{t.lower()}_validation.json").is_file():
            log.warning("%s: no validation report; run `protease-pockets validate-prep -t %s` first - skipped", t, t)
            continue
        val = read_json(rep / f"{t.lower()}_validation.json")
        d = settings.data_dir / "prepared" / t / label
        run, clean, oc = read_json(d / "run_summary.json"), read_json(d / "clean.json"), read_json(d / "outcheck.json")
        plan = read_json(d / "plan.json")
        qc = val["qc"]
        triad = (oc.get("triad") or {}).get("residues", {})
        exp = read_json(d / "export" / "export.json")
        faithful = all(x["faithful_coordinates"] for v in exp.get("coordinate_exports", {}).values() for x in v.values())
        rows.append({
            "target": t, "pdb": plan["pdb_id"], "ligand": clean.get("ligand"), "checks": val["n_checks"],
            "failed": val["n_failed"], "qc_counts": qc["counts"],
            "manual_review": [x for x in qc["manual_review"] if (t, x) not in reviews],
            "reviewed": [{**reviews[(t, x)], "summary": next(i["summary"] for i in qc["items"] if i["topic"] == x)}
                         for x in qc["manual_review"] if (t, x) in reviews],
            "qc_items": {i["topic"]: i for i in qc["items"]}, "his": (triad.get("H") or {}).get("name"),
            "asp": (triad.get("D") or {}).get("name"), "exports_faithful": faithful,
            "unmapped_heavy": exp.get("atom_map", {}).get("unmapped_heavy"), "deviations": _deviations(run, clean),
            "reproducible": val["run_to_run"] is not None and all(c["passed"] for c in val["run_to_run"]["checks"]),
        })
    return rows


def write(settings: Settings, rows: list[dict[str, Any]], out_dir: Path) -> list[Path]:
    out_dir.mkdir(parents=True, exist_ok=True)
    L = ["# Phase 3 summary: ten prepared and quality-controlled complexes", "", f"Generated {utc_now()}.", "",
         "**Milestone 3 is not declared here.** It needs the review of the user: this document lists what passed, what is "
         "flagged for manual review (report-only, D33) and every deviation from the reference protocol.", "",
         "Factor D (CFD) is the **negative control** of the comparison (D16).", "",
         _tbl([[r["target"], r["pdb"], r["ligand"], f"{r['checks'] - r['failed']}/{r['checks']}",
                "yes" if r["reproducible"] else "NO", r["his"], r["asp"], "yes" if r["exports_faithful"] else "NO",
                f"{len(r['manual_review'])} open, {len(r['reviewed'])} reviewed"] for r in rows],
              ["target", "PDB", "ligand", "validation checks", "run1 = run2", "cat. His", "Asp (S1 triad)",
               "PDB/mmCIF faithful", "QC items flagged"]), "",
         "## Items flagged for manual review (Spec 3.3), still open", ""]
    for r in rows:
        if not r["manual_review"]:
            continue
        L.append(f"### {r['target']} ({r['pdb']})")
        L += [f"* **{t}**: {r['qc_items'][t]['summary']}" for t in r["manual_review"]]
        L.append("")
    if not any(r["manual_review"] for r in rows):
        L += ["None.", ""]
    if any(r["reviewed"] for r in rows):
        L += ["## Flagged items reviewed by a human (`config/curation/qc_review.yaml`)", ""]
        L += [f"* {r['target']}, **{x['topic']}**: {x['decision']} by {x['by']} on {x['date']} (flag: {x['summary']})"
              for r in rows for x in r["reviewed"]]
        L.append("")
    L += ["## Deviations from the reference protocol", "",
          "Overrides (`config/preparation/targets/*.yaml`), plan notes, cleaning decisions and export deviations per target.", ""]
    for r in rows:
        L.append(f"### {r['target']}")
        L += [f"* {d}" for d in r["deviations"]] or ["* none"]
        L.append("")
    path = out_dir / "phase3_summary.md"
    path.write_text("\n".join(L))
    write_json(out_dir / "phase3_summary.json", {"generated": utc_now(), "targets": rows})
    return [path, out_dir / "phase3_summary.json"]
