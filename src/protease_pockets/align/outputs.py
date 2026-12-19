"""Phase 5 output files (Spec 5.3, 5.6, 5.7): per-target alignment record and transformed complex, global tables."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from ..prep import export_files
from .kabsch import apply
from .matrices import FIELDS
from .structures import Protein, rid

METRIC_COLUMNS = ["n_reference", "n_mapped", "n_missing", "coverage_percent", "n_fit", "n_rejected_outliers",
                  "ca_rmsd_fit", "ca_rmsd_all_mapped", "backbone_rmsd_fit", "backbone_rmsd_all_mapped",
                  "sequence_identity_percent", "blosum62_sum", "blosum62_mean"]


def _csv(path: Path, header: list[str], rows: list[list[Any]]) -> None:
    with path.open("w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(header)
        w.writerows([["" if v is None else (round(v, 4) if isinstance(v, float) else v) for v in r] for r in rows])


def _json(path: Path, obj: Any) -> None:
    def conv(o: Any) -> Any:
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
        if isinstance(o, tuple):
            return list(o)
        raise TypeError(type(o))
    path.write_text(json.dumps(obj, indent=1, default=conv) + "\n")


def metric_columns(m: dict[str, Any]) -> list[str]:
    return METRIC_COLUMNS + [k for k in m if k.startswith("fraction_within_")]


def transformed_complex(outdir: Path, tgt: Protein, r: np.ndarray, t: np.ndarray) -> dict[str, Any]:
    """Whole complex (protein, ligand, waters, hets) moved into the MASP-2 frame with the pocket-only transform."""
    rows = json.loads(tgt.complex_atoms_path.read_text())
    xyz = apply(r, t, np.array([[a["x"], a["y"], a["z"]] for a in rows]))
    rows = [{**a, "x": round(float(p[0]), 3), "y": round(float(p[1]), 3), "z": round(float(p[2]), 3)}
            for a, p in zip(rows, xyz)]
    stem = f"{tgt.target}_{tgt.pdb_id}_in_MASP2_frame"
    cif, pdb = outdir / f"{stem}.cif", outdir / f"{stem}.pdb"
    export_files.build_structure(rows, stem).make_mmcif_document().write_file(str(cif))
    alias = export_files.pdb_aliases(rows)
    prows = [{**a, "resname": alias.get(a["resname"], a["resname"])} for a in rows]
    export_files.build_structure(prows, stem).write_pdb(str(pdb))
    res = {"mmcif": export_files.round_trip(rows, cif, "mmcif"), "pdb": export_files.round_trip(prows, pdb, "pdb"),
           "pdb_residue_name_aliases": alias, "n_atoms": len(rows)}
    bad = [f for f in ("mmcif", "pdb") if not res[f]["faithful_coordinates"]]
    if bad:
        raise RuntimeError(f"{tgt.target}: transformed structure round trip failed for {bad}")
    return {"files": [cif.name, pdb.name], "round_trip": res}


def write_target(outdir: Path, ref: Protein, tgt: Protein, res: dict[str, Any], frozen: list[str],
                 meta: dict[str, Any], maegz: dict[str, Any] | None = None) -> dict[str, Any]:
    outdir.mkdir(parents=True, exist_ok=True)
    fit, m = res["fit"], res["metrics"]
    by_ref = {p["reference"]: p for p in m["positions"]}
    rows = []
    for a in res["assignment"]:
        i = rid(a["reference"])
        p = by_ref.get(i)
        rows.append([i, ref.residues[a["reference"]]["resname"], rid(a["target"]) if a["target"] else "unmapped",
                     p["target_resname"] if p else "", a["distance"], rid(a["nearest"]), a["nearest_distance"],
                     p["ca_deviation"] if p else None, p["backbone_rmsd"] if p else None,
                     ("fit" if p["in_fit"] else "outlier") if p else "", p["identical"] if p else "",
                     p["blosum62"] if p else ""])
    _csv(outdir / "correspondence.csv",
         ["masp2_residue", "masp2_resname", "target_residue", "target_resname", "seed_ca_distance",
          "seed_nearest_ca", "seed_nearest_distance", "final_ca_deviation", "final_backbone_rmsd", "fit_status",
          "identical", "blosum62"], rows)
    structure = transformed_complex(outdir, tgt, fit["rotation"], fit["translation"])
    if maegz:
        structure["maegz"] = maegz          # full bond table; the PDB/mmCIF carry coordinates only (D74)
        structure["files"] = structure["files"] + [maegz["file"]]
    rec = {"target": tgt.target, "pdb_id": tgt.pdb_id, "reference": {"target": ref.target, "pdb_id": ref.pdb_id},
           "frame_convention": "x_masp2 = R @ x_target + t (Angstrom)",
           "selected_masp2_reference_residue_ids": [rid(r) for r, _ in res["pairs"]],
           "selected_target_residue_ids": [rid(t) for _, t in res["pairs"]],
           "unmapped_masp2_residue_ids": [rid(a["reference"]) for a in res["assignment"] if a["target"] is None],
           "n_mapped": m["n_mapped"], "n_missing": m["n_missing"],
           "fit_atoms": res["fit_atoms"],
           "rejected_outlier_pairs": [{"reference": rid(res["pairs"][i][0]), "target": rid(res["pairs"][i][1])}
                                      for i in fit["rejected"]],
           "transformation": {"rotation": fit["rotation"], "translation": fit["translation"],
                              "matrix_4x4": np.vstack([np.hstack([fit["rotation"], np.asarray(fit["translation"])[:, None]]),
                                                       [0, 0, 0, 1]])},
           "refinement": {"history": fit["history"], "stop_reason": fit["stop_reason"]},
           "seed": {k: v for k, v in res["seed"].items() if k != "ska_stdout"},
           "metrics": {k: v for k, v in m.items() if k != "positions"}, "positions": m["positions"],
           "pocketome_alignment_score": "not available (pocketome has no such score; D54)",
           "qc": res["qc"], "transformed_structure": structure, "provenance": meta}
    _json(outdir / "alignment.json", rec)
    (outdir / "seed_ska_output.txt").write_text(res["seed"].get("ska_stdout") or "")
    return {"alignment": "alignment.json", "correspondence": "correspondence.csv", "structures": structure["files"]}


def write_global(out: Path, ref: Protein, frozen: list[str], results: dict[str, dict[str, Any]],
                 mats: dict[str, Any], meta: dict[str, Any], files: dict[str, Any]) -> None:
    targets = list(results)
    maps = {t: {rid(r): rid(k) for r, k in results[t]["pairs"]} for t in targets}
    names = {t: {p["reference"]: p["target_resname"] for p in results[t]["metrics"]["positions"]} for t in targets}
    rows = []
    for i in frozen:
        k = tuple(i.split(":"))
        row = [f"{i} {ref.residues[(k[0], int(k[1]), k[2])]['resname']}"]
        for t in targets:
            row.append(f"{maps[t][i]} {names[t][i]}" if i in maps[t] else "unmapped")
        rows.append(row)
    _csv(out / "correspondence_table.csv", ["MASP2"] + targets, rows)
    cols = metric_columns(next(iter(results.values()))["metrics"])
    _csv(out / "alignment_metrics.csv", ["target", "pdb_id"] + cols,
         [[t, results[t]["pdb_id"]] + [results[t]["metrics"][c] for c in cols] for t in targets])
    names_all = mats["proteins"]
    for fld in FIELDS:
        _csv(out / f"matrix_{fld}.csv", [""] + names_all,
             [[x] + [mats["values"][fld][x][y] for y in names_all] for x in names_all])
    hl = {"note": "Residues to highlight (Spec 5.7); structures are in the MASP-2 frame. MASP-2 = Phase 3 export.",
          ref.target: {"structure": f"data/prepared/{ref.target}/{meta['preparation_run']}/export/"
                                    f"{ref.target}_{ref.pdb_id}_complex.cif", "residues": frozen,
                       "ligand_for_display_only": True}}
    for t in targets:
        hl[t] = {"structure": f"data/alignments/{t}/{files[t]['structures'][0]}",
                 "residues": [rid(k) for _, k in results[t]["pairs"]]}
    (out / "highlight_residues.yaml").write_text(yaml.safe_dump(hl, sort_keys=False))
    _json(out / "matrices.json", {"matrices": mats, "provenance": meta})
