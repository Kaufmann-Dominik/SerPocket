"""Stage 1 step orchestration: each step reads/writes files and records a manifest.

Steps (all resumable; ``force=True`` re-runs):

    targets  → data/metadata/targets_resolved.json
    search   → data/metadata/candidates/{target}.json          (Tier A metadata)
    fetch    → data/raw/{target}/{pdb}.cif (+ validation XML), data/raw/MANIFEST.tsv
    annotate → data/metadata/annotations/{target}.json         (Tier B structure analysis)
    evidence → data/metadata/evidence/{target}.json            (affinity + drug status)
    rank     → reports/structure_selection/*.csv
    report   → reports/structure_selection/*.md / selected_structures.yaml
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Callable

from .config import Settings
from .http_cache import HttpClient
from .provenance import StepManifest, StepStore, read_json, sha256_file, write_json

log = logging.getLogger(__name__)


class Pipeline:
    def __init__(self, settings: Settings, offline: bool = False, force: bool = False, refresh: bool = False):
        self.s = settings
        self.force = force
        self.store = StepStore(settings.project_root)
        self.client = HttpClient(settings.data_dir / "metadata" / "api_cache", offline=offline, refresh=refresh)

    # ------------------------------------------------------------------ paths
    @property
    def meta_dir(self) -> Path:
        return self.s.data_dir / "metadata"

    def targets_file(self) -> Path:
        return self.meta_dir / "targets_resolved.json"

    def candidates_file(self, tid: str) -> Path:
        return self.meta_dir / "candidates" / f"{tid}.json"

    def annotations_file(self, tid: str) -> Path:
        return self.meta_dir / "annotations" / f"{tid}.json"

    def evidence_file(self, tid: str) -> Path:
        return self.meta_dir / "evidence" / f"{tid}.json"

    def raw_dir(self, tid: str) -> Path:
        return self.s.data_dir / "raw" / tid

    def target_ids(self, only: list[str] | None) -> list[str]:
        ids = [t.id for t in self.s.targets.targets]
        if only:
            unknown = set(only) - set(ids)
            if unknown:
                raise ValueError(f"unknown target(s) {sorted(unknown)}")
            return [i for i in ids if i in only]
        return ids

    # ------------------------------------------------------------------ helpers
    def _run_step(self, step: str, key: str, inputs: dict[str, Path], config_names: list[str],
                  fn: Callable[[], list[Path]], extra_inputs: dict[str, str] | None = None) -> bool:
        """Run ``fn`` unless an identical previous run exists. Returns True when executed."""
        hashes = {name: sha256_file(p) for name, p in inputs.items() if p.is_file()}
        hashes.update(extra_inputs or {})
        cfg_hash = self.s.hash_of(*config_names)
        manifest = StepManifest(step=step, key=key, inputs=hashes, config_hash=cfg_hash)
        if not self.force and self.store.is_current(manifest):
            log.info("%s[%s]: up to date (use --force to re-run)", step, key)
            return False
        outputs = fn()
        self.store.save(manifest, outputs)
        return True

    # ------------------------------------------------------------------ step: targets
    def targets(self, only: list[str] | None = None) -> Path:
        from .uniprot import resolve_all

        out = self.targets_file()

        def work() -> list[Path]:
            data = resolve_all(self.s, self.client)
            write_json(out, data)
            return [out]

        self._run_step("targets", "all", {}, ["targets.yaml"], work,
                       extra_inputs={"offline": str(self.client.offline)})
        return out

    def resolved_targets(self) -> dict[str, Any]:
        if not self.targets_file().is_file():
            raise FileNotFoundError("run `protease-pockets targets` first")
        return read_json(self.targets_file())

    # ------------------------------------------------------------------ step: search
    def search(self, only: list[str] | None = None) -> list[Path]:
        from .pdb_search import fetch_entries, search_entries, summarise_entry

        cfg = self.s.selection
        written = []
        for tid in self.target_ids(only):
            target = self.s.targets.get(tid)
            out = self.candidates_file(tid)

            def work(target=target, out=out) -> list[Path]:
                by_acc: dict[str, list[str]] = {}
                for acc in target.accessions:
                    by_acc[acc] = search_entries(self.client, cfg.endpoints["rcsb_search"], acc,
                                                 cfg.search.experimental_methods)
                    log.info("search %s %s: %d entries", target.id, acc, len(by_acc[acc]))
                ids = sorted({i for v in by_acc.values() for i in v})
                entries = fetch_entries(self.client, cfg.endpoints["rcsb_graphql"], ids,
                                        cfg.search.graphql_batch_size)
                summaries = [summarise_entry(e, target.accessions) for e in entries]
                for s in summaries:
                    s["matched_accessions"] = sorted(a for a, v in by_acc.items() if s["pdb_id"] in v)
                write_json(out, {"target": target.id, "accessions": by_acc, "n_entries": len(summaries),
                                 "entries": summaries})
                return [out]

            self._run_step("search", tid, {}, ["targets.yaml", "selection.yaml"], work,
                           extra_inputs={"offline": str(self.client.offline)})
            written.append(out)
        return written

    # ------------------------------------------------------------------ step: fetch (Tier A → Tier B)
    def _chembl(self):
        from .chembl import ChemblClient

        return ChemblClient(self.client, self.s.selection.endpoints["chembl"])

    def tier_file(self, tid: str) -> Path:
        return self.meta_dir / "prescreen" / f"{tid}.json"

    def fetch(self, only: list[str] | None = None) -> list[Path]:
        from .pdb_search import download_entry, update_manifest
        from .structure_selection import is_additive, prescreen, tier_b_ids

        cfg = self.s.selection
        resolved = self.resolved_targets()
        written = []
        for tid in self.target_ids(only):
            cand_path = self.candidates_file(tid)
            out = self.tier_file(tid)

            def work(tid=tid, cand_path=cand_path, out=out) -> list[Path]:
                cands = read_json(cand_path)["entries"]
                keys = {n["inchikey"] for e in cands for n in e["nonpolymers"]
                        if n.get("inchikey") and not is_additive(n.get("comp_id"), cfg.ligands)}
                crossrefs: dict[str, set[str]] = {}
                for e in cands:
                    for n in e["nonpolymers"]:
                        if n.get("inchikey"):
                            crossrefs.setdefault(n["inchikey"], set()).update(
                                r.split(":", 1)[1] for r in n.get("related", []) if r.startswith("ChEMBL:"))
                resolved_mols = self._chembl().resolve_ligands(keys, crossrefs)
                mols = {k: m for k, (m, _) in resolved_mols.items()}
                match = {k: mt for k, (_, mt) in resolved_mols.items()}
                phase = {k: (float(m["max_phase"]) if m.get("max_phase") not in (None, "") else None)
                         for k, m in mols.items()}
                pre = prescreen(cands, resolved[tid], cfg, phase)
                ids = tier_b_ids(pre, cfg.tiers.tier_b_top_k, cfg.tiers.tier_b_top_k_polypeptide)
                revisions = {e["pdb_id"]: e["revision"] for e in cands}
                files = []
                for pdb_id in ids:
                    got = download_entry(self.client, cfg.endpoints, self.raw_dir(tid), pdb_id, revisions.get(pdb_id))
                    files.extend(f for f in got.values() if f is not None)
                update_manifest(self.s.data_dir / "raw" / "MANIFEST.tsv", self.s.project_root, files)
                write_json(out, {"target": tid, "tier_b": ids, "prescreen": pre,
                                 "chembl_molecules": {k: {"chembl_id": m.get("molecule_chembl_id"),
                                                          "pref_name": m.get("pref_name"),
                                                          "max_phase": m.get("max_phase"),
                                                          "match": match.get(k),
                                                          "chembl_inchikey": (m.get("molecule_structures") or {})
                                                          .get("standard_inchi_key")}
                                                      for k, m in sorted(mols.items())}})
                log.info("fetch %s: %d/%d entries pass pre-screen, %d in Tier B", tid,
                         sum(p["passes"] for p in pre), len(pre), len(ids))
                return [out]

            self._run_step("fetch", tid, {"candidates": cand_path}, ["selection.yaml"], work)
            written.append(out)
        return written

    # ------------------------------------------------------------------ step: annotate
    def annotate(self, only: list[str] | None = None) -> list[Path]:
        from .annotate import annotate_entry

        cfg = self.s.selection
        resolved = self.resolved_targets()
        written = []
        for tid in self.target_ids(only):
            target = self.s.targets.get(tid)
            tier_path = self.tier_file(tid)
            out = self.annotations_file(tid)

            def work(tid=tid, target=target, tier_path=tier_path, out=out) -> list[Path]:
                from .pdb_search import verify_raw

                tier = read_json(tier_path)
                cands = {e["pdb_id"]: e for e in read_json(self.candidates_file(tid))["entries"]}
                results = []
                for pdb_id in tier["tier_b"]:
                    cif = self.raw_dir(tid) / f"{pdb_id}.cif"
                    if not verify_raw(cif):
                        raise RuntimeError(f"{cif}: missing or checksum mismatch (run `fetch`)")
                    val = self.raw_dir(tid) / f"{pdb_id}_validation.xml.gz"
                    try:
                        results.append(annotate_entry(cands[pdb_id], cif, val if val.exists() else None,
                                                      resolved[tid], target, cfg))
                    except Exception as exc:  # noqa: BLE001 - one bad entry must not stop the target
                        log.exception("%s %s: annotation failed", tid, pdb_id)
                        results.append({"pdb_id": pdb_id, "error": f"{type(exc).__name__}: {exc}"})
                write_json(out, {"target": tid, "entries": results})
                return [out]

            self._run_step("annotate", tid, {"tier": tier_path, "targets": self.targets_file()},
                           ["targets.yaml", "selection.yaml"], work)
            written.append(out)
        return written

    # ------------------------------------------------------------------ step: evidence
    def evidence(self, only: list[str] | None = None) -> list[Path]:
        from .affinity_search import (best_affinity_class, from_bindingdb, from_chembl, from_curation, from_rcsb,
                                      summarise_value)
        from .drug_classification import classify, clinical_trials, fda_applications

        cfg = self.s.selection
        chembl = self._chembl()
        chembl.status()
        aff_cur = (self.s.curation("affinity_evidence.yaml") or {}).get("entries", [])
        drug_cur = (self.s.curation("drug_status_evidence.yaml") or {}).get("entries", [])
        resolved = self.resolved_targets()
        written = []
        for tid in self.target_ids(only):
            ann_path, tier_path = self.annotations_file(tid), self.tier_file(tid)
            out = self.evidence_file(tid)

            def work(tid=tid, ann_path=ann_path, tier_path=tier_path, out=out) -> list[Path]:
                ann = read_json(ann_path)["entries"]
                tier = read_json(tier_path)
                cands = {e["pdb_id"]: e for e in read_json(self.candidates_file(tid))["entries"]}
                chembl_map = tier["chembl_molecules"]
                ents = {e["accession"]: e for e in resolved[tid]["entities"]}

                # ligands to evaluate: every active-site small-molecule binder of every Tier B entry
                ligs: dict[str, dict] = {}
                polys: dict[str, dict] = {}
                for e in ann:
                    if "error" in e:
                        continue
                    acc = next((c["accession"] for c in e["chains"] if c["chain"] == e["primary_chain"]), None)
                    for b in e.get("active_site_binders", []):
                        if b["kind"] == "polypeptide":
                            pp = next(p for p in e["polypeptide_partners"] if f"{p['chain']}:polypeptide" == b["key"])
                            polys[f"{e['pdb_id']}:{pp['chain']}"] = {"pdb_id": e["pdb_id"], "chain": pp["chain"],
                                                                     "description": pp["description"], "accession": acc}
                            continue
                        lg = next(l for l in e["ligands"] if l["key"] == b["key"])
                        key = lg["ccd"].get("inchikey") or f"CCD:{lg['ccd'].get('comp_id')}"
                        rec = ligs.setdefault(key, {"inchikey": lg["ccd"].get("inchikey"), "comp_ids": set(),
                                                    "pdb_ids": set(), "accessions": set(), "name": lg["ccd"].get("name")})
                        rec["comp_ids"].add(lg["ccd"].get("comp_id"))
                        rec["pdb_ids"].add(e["pdb_id"])
                        if acc:
                            rec["accessions"].add(acc)

                # ChEMBL targets per accession
                tmap: dict[str, dict[str, str]] = {}
                for acc in ents:
                    tmap[acc] = {t["target_chembl_id"]: t["pref_name"] for t in chembl.targets_for_uniprot(acc)}

                # molecule families (parent + salts) for all matched ligands
                mol_keys: dict[str, str] = {}  # chembl molecule id -> standard inchikey
                fam: dict[str, list[str]] = {}
                for key, rec in ligs.items():
                    m = chembl_map.get(rec["inchikey"] or "")
                    if not m or not m.get("chembl_id"):
                        continue
                    ids = chembl.molecule_family(m["chembl_id"])
                    fam[key] = ids
                    for i in ids:
                        mol_keys[i] = m.get("chembl_inchikey") or rec["inchikey"]

                activities: list[dict] = []
                for acc, targets in tmap.items():
                    all_ids = sorted({i for ids in fam.values() for i in ids})
                    for k in range(0, len(all_ids), 40):
                        activities += chembl.activities(all_ids[k:k + 40], targets)
                doc_ids = sorted({a["document_chembl_id"] for a in activities if a.get("document_chembl_id")})
                docs = {d: chembl.document(d) for d in doc_ids}

                result_ligs = {}
                for key, rec in sorted(ligs.items()):
                    records = []
                    accs = sorted(rec["accessions"]) or list(ents)
                    for acc in accs:
                        species = ents[acc]["organism"]
                        acts = [a for a in activities if a.get("molecule_chembl_id") in fam.get(key, [])
                                and a.get("target_chembl_id") in tmap.get(acc, {})]
                        records += from_chembl(acts, docs, rec["inchikey"], mol_keys, acc, tmap.get(acc, {}), species)
                        for pdb_id in sorted(rec["pdb_ids"]):
                            for comp in sorted(rec["comp_ids"]):
                                records += from_rcsb(cands[pdb_id], comp, rec["inchikey"], acc)
                        for comp in sorted(rec["comp_ids"]):
                            records += from_curation(aff_cur, rec["inchikey"], comp, acc)
                    bdb_analogues = 0
                    for pdb_id in sorted(rec["pdb_ids"])[:3]:
                        try:
                            data = self.client.get_json(f"{cfg.endpoints['bindingdb']}/getLigandsByPDBs",
                                                        params={"pdb": pdb_id, "cutoff": 1000000, "identity": 95,
                                                                "response": "application/json"})
                            got, n_an = from_bindingdb(data, rec["inchikey"], accs[0], None, pdb_id)
                            records += got
                            bdb_analogues += n_an
                        except Exception as exc:  # noqa: BLE001 - BindingDB is supplementary
                            log.warning("BindingDB %s: %s", pdb_id, exc)
                    # de-duplicate identical measurements reported by several databases
                    seen, uniq = set(), []
                    for r in records:
                        sig = (r.measurement, r.relation, r.value, r.unit, r.reference_doi or r.reference_pmid,
                               r.source.split(" ")[0])
                        if sig not in seen:
                            seen.add(sig)
                            uniq.append(r)
                    m = chembl_map.get(rec["inchikey"] or "") or {}
                    mol = None
                    if m.get("chembl_id"):
                        mols = chembl.molecules_by_inchikey([m.get("chembl_inchikey") or rec["inchikey"]])
                        mol = next(iter(mols.values()), None) or {"molecule_chembl_id": m["chembl_id"],
                                                                 "pref_name": m.get("pref_name"),
                                                                 "max_phase": m.get("max_phase")}
                    name = (mol or {}).get("pref_name")
                    phase = float((mol or {}).get("max_phase") or 0)
                    fda = fda_applications(self.client, cfg.endpoints["openfda_drugsfda"], name) if name and phase >= 4 else []
                    trials = clinical_trials(self.client, cfg.endpoints["clinicaltrials"], name) if name and phase >= 0.5 else []
                    curated = [c for c in drug_cur if (rec["inchikey"] and c.get("inchikey") == rec["inchikey"])
                               or c.get("comp_id") in rec["comp_ids"]]
                    target_chembl_ids = {t for acc in accs for t in tmap.get(acc, {})}
                    mech = [mm for cid in fam.get(key, []) for mm in chembl.mechanisms(cid)
                            if mm.get("target_chembl_id") in target_chembl_ids] if phase >= 0.5 else []
                    ds = classify(rec["inchikey"], ",".join(sorted(rec["comp_ids"])), mol, m.get("match"), fda, trials,
                                  curated, has_activity_evidence=bool(uniq), mechanism_on_target=mech)
                    result_ligs[key] = {
                        "inchikey": rec["inchikey"], "comp_ids": sorted(rec["comp_ids"]), "name": rec["name"],
                        "pdb_ids": sorted(rec["pdb_ids"]), "accessions": accs,
                        "chembl_family": fam.get(key, []),
                        "affinities": [r.to_dict() for r in uniq],
                        "affinity_class": best_affinity_class(uniq),
                        "affinity_summary": summarise_value(uniq),
                        "bindingdb_analogues_ignored": bdb_analogues,
                        "drug": ds.to_dict(),
                    }

                result_polys = {}
                for key, p in sorted(polys.items()):
                    recs = []
                    for e in aff_cur:
                        if e.get("pdb_id") == p["pdb_id"] and e.get("binder_type") == "polypeptide" \
                                and e.get("target_accession") == p["accession"]:
                            recs += from_curation([{**e, "inchikey": None}], None, e.get("comp_id"), p["accession"]) \
                                if e.get("comp_id") else from_curation([{**e, "comp_id": "__poly__"}], None, "__poly__",
                                                                       p["accession"])
                    curated = [c for c in drug_cur if c.get("pdb_id") == p["pdb_id"]]
                    ds = classify(None, None, None, None, [], [], curated, has_activity_evidence=bool(recs))
                    result_polys[key] = {**p, "affinities": [r.to_dict() for r in recs],
                                         "affinity_class": best_affinity_class(recs),
                                         "affinity_summary": summarise_value(recs), "drug": ds.to_dict()}

                write_json(out, {"target": tid, "chembl_release": chembl.release, "ligands": result_ligs,
                                 "polypeptides": result_polys})
                log.info("evidence %s: %d ligands, %d polypeptide binders, %d ChEMBL activities", tid,
                         len(result_ligs), len(result_polys), len(activities))
                return [out]

            inputs = {"annotations": ann_path, "tier": tier_path}
            for name in ("affinity_evidence.yaml", "drug_status_evidence.yaml"):
                p = self.s.config_dir / "curation" / name
                if p.is_file():
                    inputs[name] = p
            self._run_step("evidence", tid, inputs, ["selection.yaml"], work)
            written.append(out)
        return written

    # ------------------------------------------------------------------ step: rank
    def selection_file(self, tid: str) -> Path:
        return self.meta_dir / "selection" / f"{tid}.json"

    def rank(self, only: list[str] | None = None) -> list[Path]:
        from .structure_selection import select_target

        cfg = self.s.selection
        overrides = (self.s.curation("ligand_overrides.yaml") or {}).get("overrides", [])
        resolved = self.resolved_targets()
        written = []
        for tid in self.target_ids(only):
            target = self.s.targets.get(tid)
            inputs = {"annotations": self.annotations_file(tid), "evidence": self.evidence_file(tid),
                      "tier": self.tier_file(tid)}
            ov = self.s.config_dir / "curation" / "ligand_overrides.yaml"
            if ov.is_file():
                inputs["overrides"] = ov
            out = self.selection_file(tid)

            def work(tid=tid, target=target, out=out) -> list[Path]:
                sel = select_target(target, resolved[tid], read_json(self.candidates_file(tid))["entries"],
                                    read_json(self.tier_file(tid))["prescreen"],
                                    read_json(self.annotations_file(tid))["entries"],
                                    read_json(self.evidence_file(tid)), cfg, overrides)
                write_json(out, sel)
                for acc, g in sel["groups"].items():
                    log.info("rank %s %s: %d eligible of %d; selected %s", tid, acc, g["n_eligible"], g["n_tier_b"],
                             g["selected"])
                return [out]

            self._run_step("rank", tid, inputs, ["targets.yaml", "selection.yaml"], work)
            written.append(out)
        return written

    # ------------------------------------------------------------------ step: report
    def snapshot(self) -> dict[str, str]:
        dates = {}
        for step in ("targets", "search", "fetch", "evidence"):
            stamps = [read_json(p).get("finished") or "" for p in sorted(self.store.dir.glob(f"{step}__*.json"))]
            if stamps:
                dates[step] = max(stamps)[:10]
        rel = {read_json(p).get("chembl_release") for p in sorted((self.meta_dir / "evidence").glob("*.json"))}
        snap = {"UniProt retrieval": dates.get("targets"), "RCSB search + metadata": dates.get("search"),
                "RCSB downloads (Tier B)": dates.get("fetch"), "Evidence retrieval": dates.get("evidence"),
                "ChEMBL release": ", ".join(sorted(r for r in rel if r)),
                "Raw-file manifest": "data/raw/MANIFEST.tsv"}
        snap["report_basis"] = max(v for k, v in dates.items()) if dates else None
        return snap

    def report(self) -> list[Path]:
        from .reporting import write_outputs

        cfg = self.s.selection
        tids = self.target_ids(None)
        sels = [read_json(self.selection_file(t)) for t in tids]
        cands = {t: read_json(self.candidates_file(t))["entries"] for t in tids}
        pre = {t: read_json(self.tier_file(t))["prescreen"] for t in tids}
        ev = {t: read_json(self.evidence_file(t)) for t in tids}
        paths = write_outputs(self.s.reports_dir / "structure_selection", sels, cands, pre, ev,
                              dict(cfg.scoring.weights), self.snapshot())
        self._ensure_review_template(sels)
        return paths

    def _ensure_review_template(self, sels: list[dict]) -> None:
        import yaml

        path = self.s.config_dir / "curation" / "selection_review.yaml"
        if path.exists():
            return
        data = {"reviews": {s["target"]: {"status": "pending", "approved_pdb_id": None, "approved_accession": None,
                                          "reviewer": None, "date": None, "comments": None,
                                          "proposed": s["selected"] or {a: g["selected"] for a, g in s["groups"].items()
                                                                        if g["selected"]}}
                            for s in sels}}
        header = ("# Milestone 1 curation review (human sign-off). Set status: approved | rejected, the approved\n"
                  "# pdb_id (and accession for chymotrypsin), reviewer and date. `protease-pockets validate-selection`\n"
                  "# refuses to populate data/selected/ until every target is approved.\n")
        path.write_text(header + yaml.safe_dump(data, sort_keys=False, allow_unicode=True))

    # ------------------------------------------------------------------ validate-selection
    def validate_selection(self) -> tuple[bool, list[str], Path | None]:
        import shutil

        import yaml

        from .pdb_search import verify_raw

        path = self.s.config_dir / "curation" / "selection_review.yaml"
        if not path.is_file():
            return False, [f"{path} missing — run `protease-pockets report` first"], None
        reviews = (yaml.safe_load(path.read_text()) or {}).get("reviews", {})
        problems = []
        approved = {}
        for tid in self.target_ids(None):
            rv = reviews.get(tid) or {}
            if rv.get("status") != "approved":
                problems.append(f"{tid}: review status is {rv.get('status')!r} (needs 'approved')")
                continue
            if not (rv.get("approved_pdb_id") and rv.get("reviewer") and rv.get("date")):
                problems.append(f"{tid}: approved_pdb_id, reviewer and date are required")
                continue
            sel = read_json(self.selection_file(tid))
            row = next((r for r in sel["rows"] if r["pdb_id"] == rv["approved_pdb_id"].upper()), None)
            if row is None:
                problems.append(f"{tid}: {rv['approved_pdb_id']} was not analysed at structure level")
                continue
            if not row["eligible"]:
                problems.append(f"{tid}: {row['pdb_id']} is ineligible ({'; '.join(row['reasons'])}); add a justified "
                                "override in ligand_overrides.yaml first")
                continue
            cif = self.raw_dir(tid) / f"{row['pdb_id']}.cif"
            if not verify_raw(cif):
                problems.append(f"{tid}: raw file {cif} missing or checksum mismatch")
                continue
            approved[tid] = (row, rv, cif)
        if problems:
            return False, problems, None
        sel_dir = self.s.data_dir / "selected"
        manifest = {"targets": {}}
        for tid, (row, rv, cif) in approved.items():
            dest = sel_dir / tid / cif.name
            dest.parent.mkdir(parents=True, exist_ok=True)
            if not dest.exists():
                shutil.copy2(cif, dest)
            manifest["targets"][tid] = {"pdb_id": row["pdb_id"], "accession": row["accession"],
                                        "source": str(cif.relative_to(self.s.project_root)),
                                        "sha256": sha256_file(cif), "chain": row["chain"],
                                        "ligand": row["binder"]["comp_id"] or row["binder"]["key"],
                                        "reviewer": rv["reviewer"], "date": str(rv["date"])}
        out = sel_dir / "selection_manifest.yaml"
        out.write_text(yaml.safe_dump(manifest, sort_keys=False))
        return True, [], out
