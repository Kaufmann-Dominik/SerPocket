"""Write the Phase 2 deliverables in ``reports/protein_preparation/`` from the run directories + validation result."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

from ..provenance import read_json
from .config import PrepConfig


def _tbl(rows: list[list[Any]], head: list[str]) -> str:
    out = ["| " + " | ".join(head) + " |", "|" + "|".join("---" for _ in head) + "|"]
    out += ["| " + " | ".join(str(c).replace("|", "/") for c in r) + " |" for r in rows]
    return "\n".join(out)


def _run(dir_: Path) -> dict[str, Any]:
    d = {n: read_json(dir_ / f"{n}.json") for n in ("plan", "clean", "check", "outcheck", "run_summary")}
    d["dir"] = dir_
    return d


def write_config(cfg: PrepConfig, run: dict, out: Path) -> Path:
    s = run["run_summary"]
    doc = {
        "reference_target": run["plan"]["target"], "reference_ph": cfg.reference_ph,
        "force_field": {"prepwizard_name": cfg.force_field,
                        "ffld_version": run["outcheck"].get("energy", {}).get("ffld_version"),
                        "meaning": "S-OPLS = OPLS4 choice (decision D9); the CLI default OPLS_2005 is never used"},
        "schrodinger": s["schrodinger"], "config": cfg.model_dump(),
        "derived_from_input": {k: run["plan"][k] for k in ("pdb_id", "accession", "construct",
                                                          "target_chains", "mature_chains", "triad", "ligand",
                                                          "ligand_source", "cif_sha256")},
        "overrides_applied": run["plan"]["overrides"],
        "prepwizard_commands": [c for c in s["commands"] if "prepwizard" in c],
        "mapping_to_spec_2_3": {
            "preprocessing.assign_bond_orders": "prepwizard default (CCD templates; geometry fallback)",
            "preprocessing.add_hydrogens": "prepwizard default; hydrogens removed and re-added",
            "preprocessing.inspect_disulfides": "prepwizard default (S-S bond creation); disulfides re-checked geometrically",
            "preprocessing.retain_primary_ligand": "ligand from the selection manifest is kept; Epik state (max_states 1)",
            "waters.policy": "keep_all -> -keepfarwat in both stages",
            "minimization.enabled / use_heavy_atom_restraints": "refinement.minimise -> restrained minimisation, "
                                                               "heavy atoms converged to -rmsd",
            "quality_control": "protease_pockets.schrodinger.prep_compare + prep.validation (see the validation report)",
        },
    }
    out.write_text("# Frozen preparation config of the validated reference run (generated; do not edit)\n"
                   + yaml.safe_dump(doc, sort_keys=False, width=110))
    return out


def write_protocol(cfg: PrepConfig, run: dict, out: Path, validation_name: str) -> Path:
    p, c, k, o, s = run["plan"], run["clean"], run["check"], run["outcheck"], run["run_summary"]
    f = o["preprocess_log_findings"]
    tri = o["triad"]
    inst = s["schrodinger"]
    cmds = [x for x in s["commands"] if "prepwizard" in x]
    L = [f"# {p['target']} preparation protocol (automated, `protease-pockets prepare`)", "",
         f"Structure {p['pdb_id']} (UniProt {p['accession']}), generated {s['finished']}, "
         f"Schrödinger {inst['release']} build {inst['build']}.", "",
         "## Status of this protocol", "",
         "* This protocol is executed by the pipeline. **No manual Maestro preparation was made or compared** (decision D17); "
         "equivalence to a Protein Preparation Wizard session in the GUI is not claimed.",
         "* Nothing target-specific is typed into code or config: accession, numbering, mature chains, ligand, loops, "
         "waters and termini are derived from the input mmCIF and UniProt (table below).",
         f"* Validation: see `{validation_name}`.", "",
         "## 1. Input and derived facts", "",
         _tbl([["input file", f"`{p['cif']}` (sha256 `{p['cif_sha256'][:16]}…`)"],
               ["method / resolution", f"{p['header']['method']}, {p['header']['resolution']} A (R-work {p['header']['r_work']}, "
                                       f"R-free {p['header']['r_free']})"],
               ["crystallisation pH", p["header"]["crystal_ph"]],
               ["UniProt construct", f"{p['construct'][0]}-{p['construct'][1]}"],
               ["numbering", f"UniProt numbering for all aligned residues ({len(p['residue_map'])} mapped, "
                                 f"{sum(1 for m in p['residue_map'] if m['icode'])} with insertion codes; "
                                 "table: `numbering_map.tsv` in the run directory)"],
               ["mature chains (UniProt 'Chain' features)", "; ".join(f"{m['start']}-{m['end']} {m['description']}" for m in p["mature_chains"]) or "none"],
               ["protein chains after cleaning", ", ".join(c["protein_chains"])],
               ["primary ligand", f"{c['ligand']} (source: {p['ligand_source']})"],
               ["catalytic triad (UniProt)", ", ".join(f"{a}{v}" for a, v in p["triad"].items() if v)]],
              ["item", "value"]), "",
         "## 2. Structural preprocessing", "",
         "| Spec item | What the pipeline does | Result for this structure |", "|---|---|---|",
         f"| Import, catalytic chain | UniProt numbering, split into mature chains, back-mutation to UniProt | "
         f"{'; '.join(x for x in c['log'] if x.startswith(('UniProt numbering', 'Engineered', 'Chain split')))} |",
         f"| Retain ligand | `retain_primary_ligand` | {c['ligand']} kept; Epik state at pH {cfg.reference_ph} +/- {cfg.epik_ph_range} (max {cfg.preprocessing.max_states} state) |",
         f"| Crystallographic waters | policy `{cfg.waters.policy}` (`-keepfarwat`) | {o['waters_before']} before, {o['waters_after']} after |",
         f"| Alternate conformations | prepwizard keeps the highest occupancy; listed for visual check | {k['n_altloc_residues']} residues with altlocs |",
         f"| Bond orders | CCD templates, geometry fallback | bonds assigned by geometry (atom indices, order): {'; '.join(f['bond_orders_assigned_by_geometry']) or 'none'}; CCD failures: {len(f['ccd_failures'])} |",
         f"| Missing side chains | `-fillsidechains` (Prime) | {len(f['side_chains_rebuilt'])} residues rebuilt |",
         f"| Missing loops / termini | `-fillloops` with per-chain FASTA (observed range, so no tails and no linker between mature chains); `-addOXT`; capping only artificial ends not near the ligand | loops: {'; '.join(l['from'] + '-' + l['to'] + ' (' + l['sequence'] + ')' for l in f['loops_built']) or 'none'}; models discarded for clashes {f['loop_models_discarded_for_clashes']}, accepted with clashes {f['loop_models_accepted_with_clashes']} |",
         f"| Disulfides | prepwizard creates S-S bonds; verified geometrically in the validation | see validation report |",
         f"| Nonstandard residues / modifications | none handled specially; selenomethionine -> Met by default | header PTMs: see `check_structure.txt` |",
         f"| Het groups | adjuvants removed, cofactors within {cfg.cleaning.cofactor_radius} A kept | {'; '.join(x.strip() for x in c['log'] if x.strip().startswith(('removed', 'UNKNOWN', 'kept'))) or 'none removed'} |",
         f"| Ligand chemistry | formal charge and InChI compared with the original in the validation | formal charge {o['ligand_charge']:+d} |", "",
         "Chain termini:", ""]
    L += [f"* {x.strip()}" for x in c["log"] if "terminus" in x]
    L += ["", f"Rebuilt side chains: {', '.join(x['residue'] for x in f['side_chains_rebuilt']) or 'none'}.", "",
          "## 3. Protonation and hydrogen optimisation", "",
          f"Epik (hets) at pH {cfg.reference_ph}; ProtAssign with water sampling, PROPKA at pH {cfg.reference_ph}"
          f"{' with pKa labels' if cfg.refinement.label_pkas else ''}. Catalytic residues are only reported, never forced "
          "(user decision 2026-11-03).", "",
          "Catalytic triad as prepared:", ""]
    L += [f"* {a}: {v['label']} as {v['name']}" + (f", pKa {v['pKa']}" if v["pKa"] is not None else "")
          for a, v in tri["residues"].items()]
    L += [f"* {a}: {v} A" for a, v in tri["geometry"].items()]
    L += [f"* **FLAG** {x}" for x in tri["flags"]]
    L += ["", "Flagged residues (see `check_output.txt` for all):", ""]
    L += [f"* {x}" for x in o["flagged"]] or ["* none"]
    L += ["", "Asn/Gln/His flips (visual check required):", ""]
    L += [f"* {x['residue']}" + (f" - partners {', '.join(x['partners'])}" if x["partners"] else "") for x in o["flips"]] or ["* none"]
    L += ["", "## 4. Restrained minimisation", "",
          _tbl([["force field", f"`{cfg.force_field}` (prepwizard name; OPLS4 choice, D9)"],
                ["heavy-atom RMSD cutoff", f"{cfg.refinement.heavy_atom_rmsd_cutoff} A (reached {o['minimizer_rmsd']:.3f} A)"],
                ["minimiser energy", f"{o['minimizer_energy_kcal']:.1f} kcal/mol"],
                ["bmin single point", (f"{o['energy']['total_kcal']:.1f} kcal/mol (FFLD {o['energy']['ffld_version']}; solvated, "
                                       "not comparable with the minimiser energy)") if "energy" in o else "disabled"],
                ["hydrogens only?", "no: heavy atoms are restrained, not fixed"]],
               ["parameter", "value"]), "",
          "## 5. Commands", "", "```"] + cmds + ["```", "",
          "## 6. Deviations from the generic protocol", ""]
    L += [f"* {k_}: {v}" for k_, v in p["overrides"].items()] or ["* none (generic `config/preparation/default.yaml` applied unchanged)"]
    L += [""] + [f"* note: {n}" for n in p["notes"]]
    L += ["", "## 7. Maestro GUI equivalents (for repeating by hand; not tested here)", "",
          "Protein Preparation Wizard: Preprocess (assign bond orders, add hydrogens, create disulfides, fill missing side "
          "chains and loops with Prime, Epik pH/range as above, keep waters) with the FASTA from `sequences.fasta`; "
          "Review and Modify; Refine (optimise H-bonds with water sampling, PROPKA pH, restrained minimisation, "
          f"force field {cfg.force_field}, RMSD {cfg.refinement.heavy_atom_rmsd_cutoff} A). The GUI defaults for chain "
          "handling must match: here the FASTA covers the observed range of each mature chain only, so no linker is built "
          "between the mature chains.", ""]
    out.write_text("\n".join(L) + "\n")
    return out


def write_validation_report(cfg: PrepConfig, val: dict, runs: dict[str, dict], out: Path) -> Path:
    L = [f"# {val['target']} preparation validation", "",
         f"Generated {val['generated']}. Structure {val['pdb_id']}, force field {val['force_field']}, pH {val['reference_ph']}.", "",
         "## What was and was not validated", "",
         "* **No manual Maestro reference exists** (decision D17). Milestone 2 is therefore redefined as: workflow "
         "executed, QC-validated against the original structure with fixed tolerances, and reproducible across two runs.",
         "* Equivalence to a manual Protein Preparation Wizard result is **not assessed and not claimed**.",
         "* Tolerances were fixed in `config/preparation/default.yaml` before the comparison.",
         f"* Result: {val['n_checks'] - val['n_failed']} of {val['n_checks']} checks passed"
         f"{'.' if not val['n_failed'] else ' - **FAILURES, see below**.'}", ""]
    for lab, r in val["runs"].items():
        v = r["versus_original"]
        L += [f"## Run `{lab}` versus the original structure", "",
              _tbl([["PASS" if c["passed"] else "**FAIL**", c["name"], c["value"], c["tolerance"], c["comment"]]
                    for c in v["checks"]], ["", "check", "value", "tolerance", "comment"]), ""]
        i = v["info"]
        L += ["Reported (no pass/fail tolerance):", "",
              f"* residues added by preparation (Prime): {i['residues_added_by_preparation'] or 'none'}",
              f"* waters: {i['waters']['n_a']} original / {i['waters']['n_b']} prepared; {i['waters']['retained']} retained within "
              f"{cfg.validation.versus_original.water_match_distance} A, {i['waters']['lost']} moved farther or lost, "
              f"{i['waters']['new']} without counterpart, largest shift of a retained water {i['waters']['max_shift']} A",
              f"* protonation/tautomer differences to the original model: {len(i['protonation_differences'])} residues "
              f"({len(i['binding_site_protonation_differences'])} in the binding site); "
              f"{i.get('protonation_not_comparable', 0)} residues are not comparable because the deposited model has no "
              "hydrogens", ""]
        L += [_tbl([[p["residue"], p["a"], p["b"], "yes" if p["site"] else "", p.get("note_a", "")]
                    for p in i["protonation_differences"]], ["residue", "original", "prepared", "binding site", "note"]), ""]
        L += [f"* side-chain torsions differing by more than {cfg.validation.chi_deviation_report_deg} deg: "
              f"{len(i['torsion_differences_over_threshold'])} residues (Asn/Gln/His flips are expected)", "",
              _tbl([[t["residue"], f"chi{t['chi']}", t["delta_deg"]] for t in i["torsion_differences_over_threshold"]],
                   ["residue", "torsion", "delta (deg)"]), "",
              f"* steric clashes (non-bonded, overlap > {cfg.validation.clash_allowable_overlap} A, H-bonds excluded): "
              f"original {i['clashes_original']['count']}, prepared {i['clashes_prepared']['count']}", ""]
        L += [_tbl([[w["atoms"], w["distance"]] for w in i["clashes_prepared"]["worst"][:5]],
                   ["worst prepared contacts", "distance (A)"]), ""]
    rr = val["run_to_run"]
    if rr:
        L += [f"## Run `{rr['a']}` versus run `{rr['b']}`", "",
              _tbl([["PASS" if c["passed"] else "**FAIL**", c["name"], c["value"], c["tolerance"], c["comment"]]
                    for c in rr["checks"]], ["", "check", "value", "tolerance", "comment"]), "",
              "Both runs use the same input, configuration, code and Schrödinger release. An RMSD of 0.000 A shows that the "
              "workflow is deterministic on this machine; it does not measure how sensitive the result is to small input "
              "changes.", ""]
    L += ["## Open points for manual review", "",
          "* Catalytic and binding-site protonation flagged in `check_output.txt` (His/Asp states differ from the original model "
          "wherever listed above).",
          "* Asn/Gln flips and the Prime-built residues should be inspected visually.",
          "* Ligand tautomer chosen by Epik may differ from the deposited model (see the ligand check comment).", ""]
    out.write_text("\n".join(L) + "\n")
    return out


def write_qc_report(val: dict, out: Path) -> Path:
    """Spec 3.3 quality-control report of the reference run (report-only, D33)."""
    qc = val["qc"]
    mark = {"ok": "ok", "info": "info", "expected": "EXPECTED", "manual_review": "**MANUAL REVIEW**"}
    L = [f"# {val['target']} quality control (Spec 3.3)", "",
         f"Generated {val['generated']}. Structure {val['pdb_id']}, run `{qc['run']}`.", "",
         "Report-only (decision D33): nothing here fails a run. `MANUAL REVIEW` marks a value outside the limits fixed in "
         "`config/preparation/default.yaml` (`qc:`); `EXPECTED` is a documented deviation (D16); `info` is a note.", "",
         f"Result: {qc['counts']['manual_review']} item(s) for manual review, {qc['counts']['expected']} expected, "
         f"{qc['counts']['info']} notes, {qc['counts']['ok']} ok.", ""]
    if qc["manual_review"]:
        L += ["Manual review: " + "; ".join(qc["manual_review"]), ""]
    L += [_tbl([[mark[i["status"]], i["topic"], i["summary"]] for i in qc["items"]], ["status", "topic", "finding"]), ""]
    prot = next((i for i in qc["items"] if i["topic"] == "Binding-site protonation"), None)
    if prot and prot["detail"]:
        L += ["## Ionisable binding-site residues (prepared state)", "",
              _tbl([[r["residue"], r["state"]] for r in prot["detail"]], ["residue", "state"]), ""]
    L += ["Already covered by the pass/fail checks of `" + val["target"].lower() + "_validation_report.md`: protein, binding-site and "
          "ligand heavy-atom deviation, ligand identity, disulfide connectivity, preservation of residues.", ""]
    out.write_text("\n".join(L))
    return out


def write_log(run: dict, out: Path) -> Path:
    d: Path = run["dir"]
    parts = [("commands.log", "COMMANDS"), ("clean_report.txt", "CLEANING"), ("check_structure.txt", "INPUT CHECKS"),
             ("preprocess.log", "PREPWIZARD PREPROCESS LOG"), ("refine.log", "PREPWIZARD REFINE LOG"),
             ("check_output.txt", "OUTPUT CHECKS")]
    text = [f"# Preparation log of run {d.name} ({d})", ""]
    for name, title in parts:
        text += [f"{'=' * 20} {title} ({name}) {'=' * 20}", (d / name).read_text() if (d / name).is_file() else "(missing)", ""]
    out.write_text("\n".join(text))
    return out


def write_all(cfg: PrepConfig, val: dict, run_dirs: dict[str, Path], reference_label: str, out_dir: Path) -> list[Path]:
    t = val["target"].lower()
    out_dir.mkdir(parents=True, exist_ok=True)
    runs = {lab: _run(d) for lab, d in run_dirs.items()}
    ref = runs[reference_label]
    return [write_config(cfg, ref, out_dir / f"{t}_preparation_config.yaml"),
            write_protocol(cfg, ref, out_dir / f"{t}_preparation_protocol.md", f"{t}_validation_report.md"),
            write_validation_report(cfg, val, runs, out_dir / f"{t}_validation_report.md"),
            write_log(ref, out_dir / f"{t}_preparation_log.txt"),
            write_qc_report(val, out_dir / f"{t}_qc_report.md")]
