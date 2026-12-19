"""Preparation driver: check → clean → preprocess → refine → output check, all resumable step manifests.

One run = one directory ``data/prepared/<TARGET>/<label>/``. The input is only the approved mmCIF of the target
(``data/selected``); everything else is derived or comes from ``config/preparation``.
"""

from __future__ import annotations

import logging
import shutil
from pathlib import Path
from typing import Any, Callable

import yaml

from ..config import Settings
from ..http_cache import HttpClient
from ..provenance import StepManifest, StepStore, runtime_info, sha256_file, utc_now, write_json
from ..schrodinger_bridge import Bridge, SchrodingerJobError
from . import cif_facts, export_files, prepwizard_cmd
from .config import PrepConfig, load_het_groups, load_prep_config
from .plan import build_plan, selected_entry
from .reporting import log_findings

log = logging.getLogger(__name__)

CONFIG_FILES = ["preparation/default.yaml", "preparation/het_groups.yaml"]


class PrepRun:
    def __init__(self, settings: Settings, target: str, label: str = "run1", offline: bool = False,
                 force: bool = False, dry_run: bool = False, cif: Path | None = None):
        self.s, self.target, self.label, self.force, self.dry_run = settings, target, label, force, dry_run
        self.cfg: PrepConfig
        self.cfg, self.cfg_files = load_prep_config(settings, target)
        self.het = load_het_groups(settings)
        self.entry = selected_entry(settings, target) if cif is None else {"cif": str(cif), "accession": None,
                                                                         "ligand": None, "pdb_id": cif.stem}
        self.cif = Path(self.entry["cif"])
        self.dir = settings.data_dir / "prepared" / target / label
        self.store = StepStore(settings.project_root)
        self.client = HttpClient(settings.data_dir / "metadata" / "api_cache", offline=offline)
        self.bridge = Bridge(settings.environment.schrodinger, dry_run=dry_run)
        self.plan: dict[str, Any] = {}
        self.results: dict[str, Any] = {}

    # ------------------------------------------------------------------ helpers
    def _config_names(self) -> list[str]:
        return CONFIG_FILES + [str(p.relative_to(self.s.config_dir)) for p in self.cfg_files[1:]]

    def _step(self, name: str, inputs: dict[str, Path], fn: Callable[[], list[Path]]) -> bool:
        hashes = {k: sha256_file(p) for k, p in inputs.items() if p.is_file()}
        manifest = StepManifest(step=name, key=f"{self.target}_{self.label}", inputs=hashes,
                                config_hash=self.s.hash_of(*self._config_names()))
        if not self.force and not self.dry_run and self.store.is_current(manifest):
            log.info("%s[%s %s]: up to date (use --force to re-run)", name, self.target, self.label)
            return False
        n0 = len(self.bridge.commands)
        outputs = fn()
        if not self.dry_run:
            with open(self.dir / "commands.log", "a") as fh:
                fh.write(f"# {name} {utc_now()}\n" + "".join(c + "\n" for c in self.bridge.commands[n0:]))
            self.store.save(manifest, outputs)
        return True

    def _load(self, name: str) -> dict[str, Any]:
        import json

        p = self.dir / f"{name}.json"
        return json.loads(p.read_text()) if p.is_file() else {}

    def _load_export(self) -> dict[str, Any]:
        import json

        p = self.dir / "export" / "export.json"
        return json.loads(p.read_text()) if p.is_file() else {}

    def _utility(self, jobname: str, args: list[str], stage_log: str) -> None:
        proc = self.bridge.run_utility("prepwizard", args, timeout=self.cfg.jobs.timeout_s, cwd=self.dir)
        (self.dir / f"{jobname}.stdout.txt").write_text(proc.stdout + proc.stderr)
        if self.dry_run:
            return
        if proc.returncode != 0 or not (self.dir / args[1]).is_file():
            raise SchrodingerJobError(f"prepwizard {jobname} failed (exit {proc.returncode}):\n"
                                      f"{(proc.stdout + proc.stderr)[-3000:]}")
        if not (self.dir / stage_log).is_file():
            raise SchrodingerJobError(f"prepwizard {jobname}: log {stage_log} missing")

    # ------------------------------------------------------------------ run
    def run(self) -> Path:
        self.dir.mkdir(parents=True, exist_ok=True)
        self.plan = build_plan(self.s, self.client, self.cfg, self.het, self.cif, self.target,
                               accession=self.entry.get("accession"), ligand=self.entry.get("ligand"),
                               chain=self.entry.get("chain"))
        write_json(self.dir / "plan.json", self.plan)
        (self.dir / "resolved_config.yaml").write_text(
            "# frozen, fully resolved preparation config of this run (generic defaults + target overrides)\n"
            + yaml.safe_dump({"target": self.target, "label": self.label, "config": self.cfg.model_dump(),
                              "derived_from_input": {k: self.plan[k] for k in (
                                  "accession", "construct", "target_chains", "mature_chains",
                                  "triad", "ligand", "ligand_source", "copies")}}, sort_keys=False))
        plan_file = self.dir / "plan.json"
        with open(self.dir / "numbering_map.tsv", "w") as fh:     # author -> UniProt, for humans and later phases
            fh.write("chain_author\tauthor_number\tinsertion_code\tuniprot_number\n")
            fh.writelines(f"{m['chain']}\t{m['auth']}\t{m['icode']}\t{m['uniprot']}\n" for m in self.plan["residue_map"])

        def check():
            meta = cif_facts.header_summary(cif_facts.read_block(self.cif))
            header = cif_facts.header_report(meta, self.het.classify, self.cfg.reference_ph, self.plan["accession"])
            res = self.bridge.run_module("prep_check", {"plan": self.plan, "outdir": str(self.dir),
                                                         "header_lines": header}, timeout=600)
            write_json(self.dir / "check.json", res)
            return [self.dir / "check_structure.txt", self.dir / "check.json"]

        def clean():
            res = self.bridge.run_module("prep_clean", {"plan": self.plan, "outdir": str(self.dir)}, timeout=900)
            write_json(self.dir / "clean.json", res)
            return [self.dir / "cleaned.maegz", self.dir / "sequences.fasta", self.dir / "clean_report.txt",
                    self.dir / "clean.json"]

        def preprocess():
            args = prepwizard_cmd.preprocess_args(self.cfg, "cleaned.maegz", "preprocess-out.maegz",
                                                  "sequences.fasta", "preprocess")
            self._utility("preprocess", args, "preprocess.log")
            return [self.dir / "preprocess-out.maegz", self.dir / "preprocess.log"]

        def refine():
            args = prepwizard_cmd.refine_args(self.cfg, "preprocess-out.maegz", "refine-out.maegz", "refine")
            self._utility("refine", args, "refine.log")
            final = self.dir / f"{self.target}_{self.plan['pdb_id']}_prepared_{self.label}.maegz"
            shutil.copy(self.dir / "refine-out.maegz", final)
            return [self.dir / "refine-out.maegz", self.dir / "refine.log", final]

        def outcheck():
            res = self.bridge.run_module("prep_outcheck", {
                "refined": str(self.dir / "refine-out.maegz"), "start": str(self.dir / "cleaned.maegz"),
                "refine_log": str(self.dir / "refine.log"), "plan": self.plan, "force_field": self.cfg.force_field,
                "reference_ph": self.cfg.reference_ph, "out_txt": str(self.dir / "check_output.txt"),
                "energy": self.cfg.energy_check.enabled, "workdir": str(self.dir / "bmin")}, timeout=1800)
            res["preprocess_log_findings"] = log_findings((self.dir / "preprocess.log").read_text())
            write_json(self.dir / "outcheck.json", res)
            return [self.dir / "check_output.txt", self.dir / "outcheck.json"]

        def export():
            prefix = f"{self.target}_{self.plan['pdb_id']}"
            exp_dir = self.dir / "export"
            res = self.bridge.run_module("prep_export", {
                "prepared": str(self.dir / f"{prefix}_prepared_{self.label}.maegz"), "original": str(self.cif),
                "plan": self.plan, "clean": self._load("clean"), "outdir": str(exp_dir), "prefix": prefix,
                "uncapped_ligand_elements": self.cfg.export.uncapped_ligand_elements}, timeout=1800)
            res["coordinate_exports"] = export_files.write_all(
                exp_dir, prefix, {"complex": "complex", "receptor": "receptor", "ligand": "ligand_prepared"})
            res["sha256"] = {p.name: sha256_file(p) for p in sorted(exp_dir.iterdir())
                             if p.is_file() and p.name != "export.json"}
            write_json(exp_dir / "export.json", res)
            return [exp_dir / "export.json", exp_dir / "atom_map.tsv"]

        self._step("prep_check", {"cif": self.cif, "plan": plan_file}, check)
        self._step("prep_clean", {"cif": self.cif, "plan": plan_file}, clean)
        cleaned, fasta = self.dir / "cleaned.maegz", self.dir / "sequences.fasta"
        self._step("prep_preprocess", {"cleaned": cleaned, "fasta": fasta}, preprocess)
        self._step("prep_refine", {"preprocess": self.dir / "preprocess-out.maegz"}, refine)
        self._step("prep_outcheck", {"refined": self.dir / "refine-out.maegz", "cleaned": cleaned}, outcheck)
        final = self.dir / f"{self.target}_{self.plan['pdb_id']}_prepared_{self.label}.maegz"
        self._step("prep_export", {"prepared": final, "cif": self.cif, "clean": self.dir / "clean.json"}, export)
        self._summary()
        return self.dir / f"{self.target}_{self.plan['pdb_id']}_prepared_{self.label}.maegz"

    def _summary(self) -> None:
        inst = self.bridge.installation
        summary = {
            "target": self.target, "label": self.label, "finished": utc_now(),
            "pdb_id": self.plan["pdb_id"], "input_cif": str(self.cif), "input_sha256": self.plan["cif_sha256"],
            "accession": self.plan["accession"], "force_field": self.cfg.force_field,
            "reference_ph": self.cfg.reference_ph,
            "schrodinger": {"root": str(inst.root), "release": inst.release, "build": inst.build},
            "overrides_applied": self.plan["overrides"], "plan_notes": self.plan["notes"],
            "commands": (self.dir / "commands.log").read_text().splitlines() if (self.dir / "commands.log").is_file() else [], "runtime": runtime_info(self.s.project_root),
            "outputs": {p.name: sha256_file(p) for p in sorted(self.dir.glob("*.maegz"))},
            "clean": self._load("clean"), "outcheck": {k: v for k, v in self._load("outcheck").items() if k != "lines"},
            "export": {k: v for k, v in (self._load_export()).items() if k != "sha256"},
        }
        write_json(self.dir / "run_summary.json", summary)
