"""Markdown report of the Phase 4 pocket (review document for Milestone 4)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from . import assemble
from .assemble import rid
from .outputs import TYPE_ORDER, key_rows


def _table(header: list[str], rows: list[list[Any]]) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def write_report(settings, target: str, built: dict[str, Any], ref: dict[str, Any], meta: dict[str, Any],
                 cfg: dict[str, Any], out: Path, figures: list[str] | None = None) -> Path:
    mind, chy, types = built["min_distance"], built["chymo_of"], built["types"]
    sens = built["sensitivity"]
    n_int = {t: sum(1 for r in built["interactions"] if r["interaction_type"] == t) for t in TYPE_ORDER}
    L = [f"# {target} pocket (Phase 4)", "",
         f"Ligand `{meta['ligand']['resname']}` of {meta['source_structure']['pdb_id']}, prepared run "
         f"`{meta['source_structure']['preparation_run']}`; Schrödinger {meta['provenance']['schrodinger_release']}; "
         f"created {meta['provenance']['created']}.", "",
         "## Reference pocket (frozen for Phase 5)", "",
         f"Rule (D39/D40): ≥ 1 qualifying interaction type and a heavy atom ≤ {cfg['pockets']['direct_cutoff']} Å of a ligand "
         f"heavy atom; water-mediated and unfavourable contacts do not qualify. **{ref['n_residues']} residues.**", ""]
    L.append(_table(["Residue", "Label", "min d (Å)", "Interaction types"],
                    [[r["id"], assemble.label_of((r["chain"], r["resnum"], r["icode"]), r["resname"], chy),
                      r["min_heavy_atom_distance"], ", ".join(r["interaction_types"])] for r in ref["residues"]]))
    ni = ref["not_included"]
    L += ["", f"- Typed interaction but outside the direct pocket: {ni['typed_outside_direct_pocket'] or 'none'}",
          f"- Water-mediated only (reported, not in the list): {ni['water_mediated_only'] or 'none'}",
          f"- Direct contact without typed interaction: {ni['direct_contact_without_typed_interaction'] or 'none'}",
          f"- Residues qualifying **only** through van-der-Waals contact: {ref['notes']['vdw_only_residues'] or 'none'} "
          "(the vdW class is broad: Maestro's good-contact ratio reaches 4.4 Å for C···C, so the reference pocket is "
          "close to the 4.0 Å direct pocket by construction)", "",
         "## Specific interactions (`key_interactions.csv`)", "",
         _table(["Residue", "Type", "Ligand role", "Protein atom ↔ ligand atom", "Distance (Å)", "Angles"],
                [[assemble.label_of((k["chain"], k["resnum"], k["icode"]), k["resname"], chy), k["interaction_type"],
                  k["ligand_role"], f"{k['protein_atom']} ↔ {k['ligand_atom']}", f"{k['distance_angstrom']} ({k['distance_kind']})",
                  (f"D-H···A {k['donor_angle_deg']}°, H···A-X {k['acceptor_angle_deg']}°" if k["donor_angle_deg"] != ""
                   else (f"ring planes {k['ring_plane_angle_deg']}°" if k["ring_plane_angle_deg"] != "" else ""))]
                 for k in key_rows(built)]), "",
         "Hydrophobic and vdW contacts are counted per residue in `interaction_fingerprint.csv`; every atom pair is in "
         "`interactions.json`.", "",
         "## Interaction counts", "", _table(["Type", "Count"], [[t, n] for t, n in n_int.items()]), "",
         "## Pockets and cutoff sensitivity", "",
         f"Direct ({cfg['pockets']['direct_cutoff']} Å): {len(built['direct'])} residues; extended "
         f"({cfg['pockets']['extended_cutoff']} Å): {len(built['extended'])} residues.", "",
         _table(["Cutoff (Å)", "Residues", "Jaccard vs " + str(sens['reference_cutoff']), "Added", "Lost"],
                [[r["cutoff"], r["n_residues"], r["jaccard_vs_reference"], ", ".join(map(rid, r["added_vs_reference"])),
                  ", ".join(map(rid, r["lost_vs_reference"]))] for r in sens["rows"]]), "",
         f"Residues present at every cutoff ({len(sens['core'])}): {', '.join(map(rid, sens['core']))}. "
         f"Variable ({len(sens['variable'])}): {', '.join(map(rid, sens['variable'])) or 'none'}. "
         f"Stable fraction {sens['fraction_stable']}.", "",
         "## Functional pocket (curated, reported only; not used by Phase 5)", "",
         "Literature-based subsite assignment in chymotrypsin numbering (config `functional.subsites`), mapped to MASP-2 by "
         "alignment. **Not reviewed** (D43); kept as a comparison set for later (D46).", "",
         _table(["Residue", "Label", "Roles"],
                [[rid(k), assemble.label_of(k, mind[k]["resname"], chy), ", ".join(v)]
                 for k, v in built["functional"]["members"].items()]), ""]
    fu = built["functional"]
    if fu["unmapped"]:
        L += ["Unmapped subsite positions: " + "; ".join(f"{u['subsite']} c{u['chymotrypsin']} ({u['reason']})" for u in fu["unmapped"]), ""]
    if fu["outside_extended_pocket"]:
        L += ["Subsite positions outside the extended pocket (not included): "
              + ", ".join(f"{o['subsite']} c{o['chymotrypsin']}={o['residue']}" for o in fu["outside_extended_pocket"]), ""]
    L += ["## Caveats", "",
          "- The S1 Asp627 is neutral (ASH) after preparation (D30); the reported H-bond to the ligand N5 is a protonation consequence.",
          "- Hydrophobic and vdW contacts use Maestro's contact-ratio definitions (no static Schrödinger API); H-bonds, "
          "salt bridges, π–π and cation–π use `structutils.interactions`.",
          "- Water bridges require two hydrogen bonds by the same criteria; waters are not comparable between structures.",
          "- Figures are made by the user (D44); no Maestro project or MAEGZ is written (D45).",
          f"- Residue ids are UniProt numbers (D22). Chymotrypsin numbers come from an alignment to {cfg['functional']['reference_accession']} "
          "checked at four anchors; they are labels, not an equivalence claim for other proteases.", ""]
    L += ["## Structure files", "", _table(["Content", "File"], [[f["content"], f"`{f['path']}`"] for f in meta.get("structure_files", [])]),
          ""]
    aliases = meta.get("structure_check", {}).get("pdb_residue_name_aliases", {})
    if aliases:
        L += [f"In the PDB files {', '.join(f'the ligand `{k}` is named `{v}`' for k, v in aliases.items())} "
              "(3-character limit); the mmCIF keeps the full name.", ""]
    if figures:
        L += ["## Figures", ""] + [f"![{Path(f).stem}](figures/{Path(f).name})" for f in figures] + [""]
    rep = settings.reports_dir / "pockets" / target
    rep.mkdir(parents=True, exist_ok=True)
    path = rep / f"{target.lower()}_pocket_report.md"
    path.write_text("\n".join(L))
    return path
