"""Markdown report of Phase 5 (review document for Milestone 5)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .matrices import FIELDS
from .outputs import metric_columns
from .structures import Protein, rid


def _fmt(v: Any) -> str:
    if v is None:
        return "–"
    if isinstance(v, float):
        return f"{v:.2f}"
    return str(v)


def _table(header: list[str], rows: list[list[Any]]) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(_fmt(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def write_report(settings, ref: Protein, frozen: list[str], results: dict[str, dict[str, Any]], mats: dict[str, Any],
                 meta: dict[str, Any], files: dict[str, Any], cfg: dict[str, Any]) -> Path:
    targets = list(results)
    neg = set(cfg["negative_controls"])
    label = {t: f"{t} (neg. control)" if t in neg else t for t in targets}
    c, f = cfg["correspondence"], cfg["fit"]
    L = ["# Phase 5 — Strict pocket alignment onto MASP-2", "",
         f"Reference: MASP-2 {ref.pdb_id}, frozen pocket `{meta['pocket_reference']['path']}` "
         f"({len(frozen)} residues, sha256 `{meta['pocket_reference']['sha256'][:12]}`), used unchanged (D50). "
         f"Preparation run `{meta['preparation_run']}`. Created {meta['created']}, version {meta['runtime'].get('protease_pockets', '')}.",
         "", "## Method (D49–D54)", "",
         "1. **Seed (correspondence only).** Schrödinger ska (`StructAlign`, as Maestro Protein Structure Alignment) "
         "superimposes the target serine-protease domain (plan.json `sp_domain`) onto the MASP-2 domain. "
         "The seed transform is recovered exactly from ska's moved coordinates and is used for nothing but step 2.",
         f"2. **Correspondence.** Each MASP-2 reference Cα gets at most one target Cα of the SP domain by a 1:1 "
         f"minimum-distance assignment; pairs farther than {c['max_ca_distance']} Å are *unmapped* (never replaced by "
         "a neighbour). No sequence alignment is used. The correspondence is geometric and depends on the seed — "
         "it is not an evolutionary assignment.",
         f"3. **Refinement (final transform).** Kabsch on the paired Cα atoms only, computed on the original target "
         f"coordinates; outliers (> max({f['outlier_factor']} × RMSD, {f['min_outlier_distance']} Å)) are rejected for up to {f['cycles']} cycles, never "
         f"below {f['min_pairs']} pairs (D52, D56). Rejected pairs stay mapped and enter every metric.",
         "4. **Metrics** use the final transform and only the mapped reference positions. Backbone = N, CA, C, O "
         "(same transform, no separate fit). Coverage and distance-bin fractions are relative to all "
         f"{len(frozen)} reference positions.",
         "", "Deviations from the specification, recorded as decisions: pocketome is used as inspiration only "
         "(D49; its pipeline runs cealign, `super` with its own pairing and re-selects the pocket by ligand distance, "
         "and saves no transform); the seed uses the whole SP domain, but only to choose the correspondence (D51); "
         "the *Pocketome alignment score* does not exist and is reported as not available; the pocket score will be "
         "defined with the user after this report (D54); no figures (D53).", "",
         "## Correspondence table (Spec 5.3)", ""]
    pos = {t: {p["reference"]: p for p in results[t]["metrics"]["positions"]} for t in targets}
    rows = []
    for i in frozen:
        k = tuple(i.split(":"))
        row = [f"{k[0]}:{k[1]}{k[2]} {ref.residues[(k[0], int(k[1]), k[2])]['resname']}"]
        for t in targets:
            p = pos[t].get(i)
            row.append("**unmapped**" if p is None else
                       f"{p['target'].rstrip(':')} {p['target_resname']}" + ("" if p["in_fit"] else " (outlier)"))
        rows.append(row)
    L += [_table(["MASP-2"] + [label[t] for t in targets], rows), "",
          "## Metrics vs MASP-2 (Spec 5.5)", ""]
    cols = metric_columns(next(iter(results.values()))["metrics"])
    L += [_table(["target", "PDB", "seed ska RMSD"] + cols,
                 [[label[t], results[t]["pdb_id"], results[t]["seed"].get("ska_rmsd")]
                  + [results[t]["metrics"][x] for x in cols] for t in targets]), "",
          "Pocketome alignment score: not available (D54).", "",
          "## Missing positions and outliers", ""]
    for t in targets:
        r = results[t]
        miss = [rid(a["reference"]) for a in r["assignment"] if a["target"] is None]
        outl = [f"{rid(r['pairs'][i][0])}→{rid(r['pairs'][i][1])}" for i in r["fit"]["rejected"]]
        chg = r["qc"]["assignment_changes_after_refinement"]
        L.append(f"- **{label[t]}**: unmapped {', '.join(miss) or 'none'}; outliers {', '.join(outl) or 'none'}; "
                 f"refinement stop `{r['fit']['stop_reason']}`; assignment changes after refinement: "
                 f"{', '.join(f'{x['reference']} {x['seed']}→{x['final']}' for x in chg) or 'none'}.")
    L += ["", "## Pairwise matrices (10 × 10, positions mapped in both proteins)", ""]
    names = mats["proteins"]
    for fld in FIELDS:
        L += [f"### {fld}", "", _table([""] + names, [[x] + [mats["values"][fld][x][y] for y in names] for x in names]), ""]
    L += ["## Quality control (Spec 5.6)", ""]
    qrows = []
    for t in targets:
        q = results[t]["qc"]
        qrows.append([label[t], q["reference_subset_of_frozen"], q["complete"], len(q["missing_reference_residues"]),
                      q["ligand_atoms_in_fit"], q["independence"]["passed"],
                      f"{q['independence']['random_motion_max_difference']:.1e}",
                      results[t]["seed"]["frame_check_max_difference"]])
    L += [_table(["target", "ref ⊆ frozen", "complete", "missing", "ligand atoms in fit", "independence",
                  "max Δ (random motion)", "MAEGZ/JSON frame Δ (Å)"], qrows), "",
          "Every alignment record (`data/alignments/<TARGET>/alignment.json`) stores the selected MASP-2 and target "
          "residue ids, the Cα atoms used for fitting, mapped/missing counts, rejected pairs, the transformation "
          "(R, t, 4×4) and all metrics.", "", "## Files", ""]
    L += [f"- `data/alignments/{t}/`: {', '.join([files[t]['alignment'], files[t]['correspondence']] + files[t]['structures'])}"
          for t in targets]
    L += ["- `data/alignments/`: correspondence_table.csv, alignment_metrics.csv, matrix_*.csv, matrices.json, "
          "highlight_residues.yaml", "",
          f"The MASP-2 reference structure (with the ligand, for display only) is the Phase 3 export "
          f"`data/prepared/{ref.target}/{meta['preparation_run']}/export/{ref.target}_{ref.pdb_id}_complex.cif`; "
          "it already defines the frame.", ""]
    out = settings.reports_dir / "comparative_analysis" / "phase5_alignment_report.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(L))
    return out
