"""Facts read from the mmCIF header (gemmi, standard environment only).

Everything target-specific that the preparation needs (UniProt accession, per-residue numbering map, construct range,
experimental conditions, unobserved residues, het groups) is derived here from the input file.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import gemmi
from gemmi import cif

_MISSING = {"?", "."}


def read_block(path: Path) -> cif.Block:
    return cif.read_file(str(path)).sole_block()


def category(block: cif.Block, name: str) -> list[dict[str, str]]:
    """Rows of an mmCIF category as dicts of plain strings ('?'/'.' kept as given)."""
    if not name.endswith("."):
        name += "."
    table = block.get_mmcif_category(name, raw=True)
    if not table:
        return []
    cols = list(table)
    n = len(table[cols[0]]) if cols else 0
    return [{c: cif.as_string(table[c][i]) for c in cols} for i in range(n)]


def first(block: cif.Block, tag: str) -> str | None:
    vals = block.find_values(tag)
    if not vals:
        return None
    v = cif.as_string(vals[0])
    return None if v in _MISSING else v


def unp_references(block: cif.Block) -> list[dict[str, Any]]:
    """UniProt references: id, accession, entity and the list of author-chain alignments (``_struct_ref_seq``)."""
    refs = {r["id"]: r for r in category(block, "_struct_ref")}
    out: dict[str, dict[str, Any]] = {}
    for rid, r in refs.items():
        if r.get("db_name") != "UNP":
            continue
        out[rid] = {"ref_id": rid, "accession": r.get("pdbx_db_accession"), "entity_id": r.get("entity_id"),
                    "alignments": []}
    for s in category(block, "_struct_ref_seq"):
        ref = out.get(s.get("ref_id"))
        if ref is None:
            continue
        try:
            ref["alignments"].append({
                "chain": s["pdbx_strand_id"], "auth_beg": int(s["pdbx_auth_seq_align_beg"]),
                "auth_end": int(s["pdbx_auth_seq_align_end"]), "db_beg": int(s["db_align_beg"]),
                "db_end": int(s["db_align_end"]), "seq_beg": int(s["seq_align_beg"]),
                "seq_end": int(s["seq_align_end"]),
            })
        except (KeyError, ValueError):
            continue
    return list(out.values())


def choose_reference(refs: list[dict[str, Any]], accession: str | None = None) -> dict[str, Any]:
    """The UniProt reference the preparation is based on: the given accession, else the only one present.

    An entry may carry several ``_struct_ref`` rows for the same accession (one per entity, e.g. thrombin light and
    heavy chain); their alignments are merged.
    """
    accs = sorted({r["accession"] for r in refs})
    if accession:
        if accession not in accs:
            raise ValueError(f"accession {accession} not among the UniProt references of the entry ({accs})")
    elif len(accs) != 1:
        raise ValueError(f"cannot decide the UniProt accession from the entry ({accs}); pass it explicitly")
    else:
        accession = accs[0]
    same = [r for r in refs if r["accession"] == accession]
    return {"accession": accession, "ref_ids": [r["ref_id"] for r in same],
            "alignments": [a for r in same for a in r["alignments"]]}


def residue_map(path: Path, ref: dict[str, Any]) -> list[dict[str, Any]]:
    """UniProt number of every aligned polymer residue, per residue (works with insertion codes).

    The mmCIF aligns entity-sequence positions (``label_seq_id``) to UniProt positions segment by segment
    (``_struct_ref_seq``); the author numbering (with insertion codes) is taken from the coordinates.
    Residues outside every alignment (expression tags, linkers) are not listed.
    """
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    out: dict[tuple[str, int, str], dict[str, Any]] = {}
    for a in ref["alignments"]:
        if a["seq_end"] - a["seq_beg"] != a["db_end"] - a["db_beg"]:
            raise ValueError(
                f"inconsistent _struct_ref_seq alignment for chain {a['chain']}: entity positions "
                f"{a['seq_beg']}-{a['seq_end']} vs UniProt {a['db_beg']}-{a['db_end']} (different lengths); "
                "the residue mapping would be wrong")
        chain = st[0].find_chain(a["chain"])
        if chain is None:
            continue
        for res in chain:
            if res.entity_type != gemmi.EntityType.Polymer or res.label_seq is None:
                continue
            if a["seq_beg"] <= res.label_seq <= a["seq_end"]:
                icode = res.seqid.icode.strip()
                key = (a["chain"], res.seqid.num, icode)
                out[key] = {"chain": a["chain"], "auth": res.seqid.num, "icode": icode,
                            "label": res.label_seq, "uniprot": a["db_beg"] + res.label_seq - a["seq_beg"]}
    rows = sorted(out.values(), key=lambda r: (r["chain"], r["label"]))
    seen: dict[tuple[str, int], dict[str, Any]] = {}
    for r in rows:   # one UniProt number per chain must belong to one residue
        k = (r["chain"], r["uniprot"])
        if k in seen:
            raise ValueError(f"UniProt position {r['uniprot']} maps to two residues of chain {r['chain']}: "
                             f"{seen[k]['auth']}{seen[k]['icode']} and {r['auth']}{r['icode']}")
        seen[k] = r
    return rows


def construct_range(ref: dict[str, Any]) -> tuple[int, int]:
    """UniProt range of the expressed construct (including unobserved ends)."""
    if not ref["alignments"]:
        raise ValueError("no _struct_ref_seq alignment for the chosen UniProt reference")
    return min(a["db_beg"] for a in ref["alignments"]), max(a["db_end"] for a in ref["alignments"])


def target_chains(ref: dict[str, Any]) -> list[str]:
    return sorted({a["chain"] for a in ref["alignments"]})


def header_summary(block: cif.Block) -> dict[str, Any]:
    """Experimental conditions and annotations shown in the pre-preparation report."""
    grow = " ".join(filter(None, [first(block, "_exptl_crystal_grow.pdbx_details"),
                                  first(block, "_exptl_crystal_grow.details")]))
    ph = first(block, "_exptl_crystal_grow.pH") or first(block, "_exptl_crystal.pH")
    if ph is None:
        m = re.search(r"pH\s*([0-9]+\.?[0-9]*)", grow, re.I)
        ph = m.group(1) if m else None
    return {
        "id": first(block, "_entry.id"),
        "title": first(block, "_struct.title"),
        "method": first(block, "_exptl.method"),
        "resolution": first(block, "_refine.ls_d_res_high") or first(block, "_reflns.d_resolution_high"),
        "r_work": first(block, "_refine.ls_R_factor_R_work"),
        "r_free": first(block, "_refine.ls_R_factor_R_free"),
        "temperature": first(block, "_diffrn.ambient_temp"),
        "space_group": first(block, "_symmetry.space_group_name_H-M"),
        "crystal_ph": ph,
        "crystallisation": grow or None,
        "organism": first(block, "_entity_src_gen.pdbx_gene_src_scientific_name")
        or first(block, "_entity_src_nat.pdbx_organism_scientific"),
        "oligomer": first(block, "_pdbx_struct_assembly.oligomeric_details"),
        "nonpoly": [(r["comp_id"], r.get("name", "")) for r in category(block, "_pdbx_entity_nonpoly")],
        "seqadv": category(block, "_struct_ref_seq_dif"),
        "unobserved": category(block, "_pdbx_unobs_or_zero_occ_residues"),
        "disulfides": [r for r in category(block, "_struct_conn") if r.get("conn_type_id") == "disulf"],
        "modres": category(block, "_pdbx_struct_mod_residue"),
    }


def residue_ranges(nums: list[int]) -> str:
    """[1,2,3,7] -> '1-3, 7'."""
    out: list[tuple[int, int]] = []
    for n in sorted(nums):
        if out and n == out[-1][1] + 1:
            out[-1] = (out[-1][0], n)
        else:
            out.append((n, n))
    return ", ".join(f"{a}-{b}" if a != b else str(a) for a, b in out)


def header_report(meta: dict[str, Any], het_class, ph: float, uniprot: str | None) -> list[str]:
    """Text part of ``check_structure.txt`` that only needs the header."""
    L = ["== Experiment =="]
    for k in ("id", "title", "method", "resolution", "r_work", "r_free", "temperature", "space_group",
              "crystal_ph", "organism", "oligomer"):
        L.append(f"  {k:12s}: {meta[k]}")
    L.append(f"  {'uniprot':12s}: {uniprot}")
    L.append(f"  crystallisation: {meta['crystallisation']}")
    if meta["crystal_ph"]:
        L.append(f"  Crystallisation pH {meta['crystal_ph']} vs. target pH {ph} -> check His/Asp/Glu states")
    L.append("== Mutations (SEQADV) ==")
    if not meta["seqadv"]:
        L.append("  none annotated")
    for r in meta["seqadv"]:
        L.append("  " + " ".join(f"{k}={v}" for k, v in r.items()
                                 if k in ("mon_id", "pdbx_auth_seq_num", "details", "db_mon_id")))
    L.append("== Het groups in entry ==")
    for c, n in meta["nonpoly"]:
        L.append(f"  {c:6s} {n[:60]:60s} -> {het_class(c)}")
    L.append("== Post-translational modifications ==")
    L.append("  " + (", ".join(r.get("comp_id", "?") for r in meta["modres"]) or "none annotated"))
    L.append("== Disulfides (author numbering) ==")
    for r in meta["disulfides"]:
        L.append(f"  {r['ptnr1_auth_comp_id']}{r['ptnr1_auth_seq_id']} - {r['ptnr2_auth_comp_id']}{r['ptnr2_auth_seq_id']}")
    L.append("== Unobserved residues (header) ==")
    byc: dict[str, list[int]] = {}
    for r in meta["unobserved"]:
        if r.get("polymer_flag") == "Y":
            try:
                byc.setdefault(r["auth_asym_id"], []).append(int(r["auth_seq_id"]))
            except (KeyError, ValueError):
                pass
    for ch, nums in sorted(byc.items()):
        L.append(f"  chain {ch}: {len(nums)} unobserved residues: {residue_ranges(nums)}")
    if not byc:
        L.append("  none")
    return L

