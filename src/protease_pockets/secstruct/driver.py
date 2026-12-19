"""DSSP driver: clean input -> mkdssp -> per-residue table with pocket membership (D73)."""

from __future__ import annotations

import csv
import logging
import shutil
from pathlib import Path
from typing import Any

import yaml
from Bio.PDB.DSSP import residue_max_acc

from ..align.structures import CAPS, load, standard_name
from ..config import Settings, read_yaml
from ..pocket.chymo_numbering import ONE2THREE
from ..provenance import runtime_info, sha256_bytes, sha256_file, utc_now, write_json
from . import annotate, dssp

log = logging.getLogger(__name__)

CONFIG = "secondary_structure/default.yaml"
POCKET_CONFIG = "pockets/default.yaml"
COLUMNS = ["chain", "resnum", "icode", "resname", "dssp8", "ss3", "acc", "rsa", "phi", "psi",
           "dssp_status", "built_by_prime", "in_sp_domain", "loop_id", "loop_name", "in_reference_pocket",
           "masp2_residue"]
LOOP_COLUMNS = ["loop_id", "loop_name", "chain", "start", "end", "n_residues", "dssp8", "anchor", "pocket_residues",
                "masp2_residues", "note"]
THREE2ONE = {v: k for k, v in ONE2THREE.items()}


class SecStructRun:
    def __init__(self, settings: Settings, label: str | None = None):
        self.s = settings
        self.cfg = read_yaml(settings.path(CONFIG))
        self.label = label or self.cfg["preparation_run"]
        self.exe = shutil.which(self.cfg["executable"])
        if self.exe is None:
            raise dssp.DSSPError(f"{self.cfg['executable']} not found in PATH (conda install -c conda-forge dssp)")
        self.out = settings.data_dir / "secondary_structure"
        self.ref_target = settings.check_reference(read_yaml(settings.path(POCKET_CONFIG))["target"], f"config/{POCKET_CONFIG}")
        self.ref_yaml_rel = f"data/pockets/{self.ref_target}/pocket_reference.yaml"
        self.ref_yaml_text = self._read(self.ref_yaml_rel)
        self.ref_yaml = yaml.safe_load(self.ref_yaml_text)
        self.pocket_pdb = self.ref_yaml["source_structure"]["pdb_id"]

    def _read(self, rel: str) -> str:
        path = self.s.project_root / rel
        if not path.is_file():
            raise dssp.DSSPError(f"{rel} not found: run the pocket definition (step 3) and alignment (step 4) first")
        return path.read_text()

    def targets(self) -> list[str]:
        return sorted((p.name for p in (self.s.data_dir / "prepared").iterdir() if (p / self.label).is_dir()),
                      key=lambda t: (t != self.ref_target, t))

    def structural_alignment(self, order: list[str]) -> tuple[dict[str, Any], Path]:
        """Structure-based alignment of every SP domain onto the reference (D73, secstruct/structalign) for the
        figures; written to data/secondary_structure/structural_alignment.csv."""
        from .plot import load_target
        from .structalign import pairwise, seed_transform

        cfg = self.cfg.get("structural_alignment", {})
        max_d = float(cfg.get("max_ca_distance", 3.0))
        ref = order[0]
        ref_rows = load_target(self.out, ref)["rows"]
        ref_prot = load(self.s.data_dir, ref, self.label)
        pairs: dict[str, list[dict[str, Any]]] = {}
        rows_of: dict[str, list[dict[str, str]]] = {}
        for t in order[1:]:
            rows_of[t] = load_target(self.out, t)["rows"]
            R, tr = seed_transform(self.s.data_dir / "alignments" / t / "alignment.json")
            pairs[t] = pairwise(ref_rows, ref_prot.residues, rows_of[t], load(self.s.data_dir, t, self.label).residues,
                                R, tr)
        path = self.out / "structural_alignment.csv"

        def rid(r: dict[str, str]) -> str:
            return f"{r['chain']}:{r['resnum']}:{r['icode']}"

        with open(path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["target", "masp2_residue", "masp2_resname", "target_residue", "target_resname",
                        "ca_distance", "within_max_distance"])
            for t, pc in pairs.items():
                for c in pc:
                    a = ref_rows[c["ref"]] if c["ref"] is not None else None
                    b = rows_of[t][c["tgt"]] if c["tgt"] is not None else None
                    w.writerow([t, rid(a) if a else "", a["resname"] if a else "", rid(b) if b else "",
                                b["resname"] if b else "", f"{c['d']:.2f}" if c["d"] is not None else "",
                                "" if c["d"] is None else c["d"] <= max_d])
        return {"ref": ref, "pairs": pairs, "max_d": max_d}, path

    def plot(self) -> list[Path]:
        from ..provenance import read_json
        from .plot import write_figures

        order = self.targets()
        aln, aln_csv = self.structural_alignment(order)
        return [aln_csv] + write_figures(self.out, self.s.reports_dir / "figures",
                                         read_json(self.out / "provenance.json"), order, aln)

    def run(self, targets: list[str] | None = None) -> Path:
        version = dssp.mkdssp_version(self.exe)
        summary: dict[str, Any] = {}
        for t in targets or self.targets():
            summary[t] = self.run_target(t)
            log.info("%s: %d residues, %s", t, summary[t]["n_residues"], summary[t]["ss3_counts"])
        write_json(self.out / "provenance.json", {
            "created": utc_now(), "mkdssp": version, "executable": self.exe, "preparation_run": self.label,
            "config": self.cfg, "config_sha256": sha256_file(self.s.path(CONFIG)),
            "pocket_reference": {"path": self.ref_yaml_rel, "pdb_id": self.pocket_pdb,
                                 "n_residues": len(self.ref_yaml["reference_residue_ids"]),
                                 "sha256": sha256_bytes(self.ref_yaml_text.encode())},
            "targets": summary, "runtime": runtime_info(self.s.project_root)})
        return self.out

    def assign_loops(self, target: str, prot: Any, table: list[dict[str, Any]]) -> list[dict[str, Any]]:
        """Loops of the SP domain from DSSP (D73): every stretch without H/E; classic names from structural anchors.

        Writes loop_id/loop_name into `table` and returns one row per loop segment for loops.csv. The 170-loop
        disulfide (first Cys in an alpha-helix, second in a beta-strand) must be unique, as before.
        """
        cfg = self.cfg["loops"]
        helix, strand = set(cfg["helix_states"]), set(cfg["strand_states"])
        lo, hi = prot.sp_domain
        by_key = {(x["chain"], x["resnum"], x["icode"]): x for x in table}
        order = [k for k in by_key if lo <= k[1] <= hi]
        ss8 = {k: by_key[k]["dssp8"] for k in order}
        segs = annotate.segments(order, ss8, set(cfg["sse_states"]))

        pairs = [(a, b) for a, b in annotate.disulfides(prot.residues, order, cfg["disulfide_max_sg"])
                 if ss8[a] in helix and ss8[b] in strand]
        if len(pairs) != 1:
            raise dssp.DSSPError(f"{target}: expected one helix-strand disulfide for the 170-loop, found {pairs}")

        def key_of(num: int | None) -> Any:
            hits = [k for k in order if k[1] == num and k[2] == ""] if num is not None else []
            return hits[0] if len(hits) == 1 else None

        triad = prot.plan["triad"]
        his = key_of(triad.get("H"))
        asp = key_of(triad.get("D"))
        if asp is None and his is not None:
            cands = [key_of(n) for n in prot.plan.get("triad_candidates", {}).get("D", [])]
            asp = annotate.nearest_asp(prot.residues, his, [c for c in cands if c is not None])
        names = annotate.name_loops(segs, ss8, {"His": his, "Asp": asp, "Ser": key_of(triad.get("S"))},
                                    pairs[0], prot.residues, cfg["disulfide_max_sg"])
        seg_name = {v["segment"]: n for n, v in names.items() if v["segment"] is not None}

        for x in table:
            x["loop_id"], x["loop_name"] = "", ""
        rows = []
        for i, sg in enumerate(segs):
            if sg["kind"] != "loop":
                continue
            name = seg_name.get(i, "")
            for k in sg["keys"]:
                by_key[k]["loop_id"], by_key[k]["loop_name"] = sg["loop_id"], name
            res = [by_key[k] for k in sg["keys"]]
            rows.append({
                "loop_id": sg["loop_id"], "loop_name": name, "chain": sg["keys"][0][0],
                "start": f"{sg['keys'][0][1]}{sg['keys'][0][2]}", "end": f"{sg['keys'][-1][1]}{sg['keys'][-1][2]}",
                "n_residues": len(res), "dssp8": "".join(x["dssp8"] for x in res),
                "anchor": names[name]["anchor"] if name else "",
                "pocket_residues": " ".join(f"{x['resname']}{x['resnum']}{x['icode']}" for x in res
                                            if x["in_reference_pocket"]),
                "masp2_residues": " ".join(x["masp2_residue"] for x in res if x["masp2_residue"]),
                "note": "",
            })
        for name, v in names.items():                      # unassigned names: note on a row without a segment
            if v["segment"] is None:
                rows.append({c: "" for c in LOOP_COLUMNS} | {"loop_name": name, "anchor": v["anchor"],
                                                             "note": f"not assigned: {v['note']}"})
        return rows

    def run_target(self, target: str) -> dict[str, Any]:
        prot = load(self.s.data_dir, target, self.label)
        export = prot.prep_dir / "export"
        atoms_json = export / "atoms_receptor.json"
        out = self.out / target
        in_cif = dssp.write_clean_input(prot.atoms, out / "dssp_input.cif")
        raw = dssp.run_mkdssp(in_cif, out / f"{target}_{prot.pdb_id}_receptor.dssp", self.exe)
        rows = dssp.parse_classic(raw)

        built = annotate.prime_built(export / "atom_map.tsv")
        corr = None if target == self.ref_target else self._read(f"data/alignments/{target}/correspondence.csv")
        pocket = annotate.reference_pocket(target, self.ref_target, self.ref_yaml, corr)
        max_acc = residue_max_acc[self.cfg["rsa_scale"]]
        lo, hi = prot.sp_domain

        expected = {k for k, r in prot.residues.items() if r["resname"] not in CAPS}
        seen: set[tuple[str, int, str]] = set()
        table: list[dict[str, Any]] = []
        for r in rows:
            key = (r["chain"], r["resnum"], r["icode"])
            if key not in prot.residues:
                raise dssp.DSSPError(f"{target}: DSSP residue {key} not in atoms_receptor.json")
            resname = standard_name(prot.residues[key]["resname"])
            aa = r["aa"].upper() if r["aa"].isupper() else "C"     # lower case = bonded cysteine
            if THREE2ONE.get(resname, "X") != aa:
                raise dssp.DSSPError(f"{target}: {key} is {resname} but DSSP reads {r['aa']}")
            seen.add(key)
            in_sp = lo <= key[1] <= hi
            table.append({
                "chain": key[0], "resnum": key[1], "icode": key[2], "resname": resname, "dssp8": r["dssp8"],
                "ss3": dssp.three_state(r["dssp8"], self.cfg["three_state"]),
                "acc": r["acc"], "rsa": round(r["acc"] / max_acc[resname], 3) if resname in max_acc else "",
                "phi": r["phi"] if r["phi"] is not None else "", "psi": r["psi"] if r["psi"] is not None else "",
                "dssp_status": "ok", "built_by_prime": key in built, "in_sp_domain": in_sp,
                "in_reference_pocket": key in pocket, "masp2_residue": pocket.get(key, ""),
            })
        # A residue without N, CA and C cannot be assigned (e.g. FXA Thr468: only N observed); it is kept with
        # dssp_status "incomplete_backbone". Any other missing residue is an error.
        for key in sorted(expected - seen):
            if prot.has_atoms(key, ["N", "CA", "C"]):
                raise dssp.DSSPError(f"{target}: residue {key} with complete backbone has no DSSP record")
            in_sp = lo <= key[1] <= hi
            table.append({
                "chain": key[0], "resnum": key[1], "icode": key[2],
                "resname": standard_name(prot.residues[key]["resname"]),
                "dssp8": "", "ss3": "", "acc": "", "rsa": "", "phi": "", "psi": "",
                "dssp_status": "incomplete_backbone",
                "built_by_prime": key in built, "in_sp_domain": in_sp,
                "in_reference_pocket": key in pocket, "masp2_residue": pocket.get(key, ""),
            })
        order = {k: i for i, k in enumerate(prot.residues)}
        table.sort(key=lambda x: order[(x["chain"], x["resnum"], x["icode"])])
        loop_rows = self.assign_loops(target, prot, table)
        lost = {k for k in pocket if k not in seen}
        if lost:
            raise dssp.DSSPError(f"{target}: pocket residues without DSSP record: {sorted(lost)}")

        csv_path = out / "dssp_residues.csv"
        with open(csv_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=COLUMNS)
            w.writeheader()
            w.writerows(table)
        with open(out / "loops.csv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=LOOP_COLUMNS)
            w.writeheader()
            w.writerows(loop_rows)
        sp = [x for x in table if x["in_sp_domain"]]
        return {
            "pdb_id": prot.pdb_id, "accession": prot.plan["accession"],
            "receptor_atoms": str(atoms_json.relative_to(self.s.project_root)),
            "receptor_atoms_sha256": sha256_file(atoms_json), "n_residues": len(table), "n_sp_domain": len(sp),
            "n_incomplete_backbone": sum(x["dssp_status"] != "ok" for x in table),
            "n_built_by_prime": sum(x["built_by_prime"] for x in table),
            "n_reference_pocket": sum(x["in_reference_pocket"] for x in table),
            "n_loops": sum(1 for r in loop_rows if r["loop_id"]),
            "named_loops": {r["loop_name"]: {k: r[k] for k in ("loop_id", "chain", "start", "end", "n_residues",
                                                              "anchor", "note")}
                            for r in loop_rows if r["loop_name"]},
            "ss3_counts": {s: sum(x["ss3"] == s for x in sp) for s in ("H", "E", "C")},
            "output": str(csv_path.relative_to(self.s.project_root)),
        }
