"""Preparation plan: everything target-specific, derived from the input mmCIF and UniProt (nothing typed in).

The plan is a JSON-serialisable dict handed to the Schrödinger-side modules.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import yaml

from ..config import Settings
from ..http_cache import HttpClient
from ..provenance import sha256_file
from ..uniprot import UNIPROT_JSON, parse_entry
from . import cif_facts
from .config import HetGroups, PrepConfig

log = logging.getLogger(__name__)


def mature_chains(chains: list[dict[str, Any]], lo: int, hi: int) -> list[dict[str, Any]]:
    """Leaf UniProt "Chain" features (containing no smaller chain), clipped to the construct [lo, hi], by start."""
    leaves = [f for f in chains if not any(
        g is not f and g["start"] >= f["start"] and g["end"] <= f["end"]
        and (g["end"] - g["start"]) < (f["end"] - f["start"]) for g in chains)]
    res = [dict(f, start=max(f["start"], lo), end=min(f["end"], hi)) for f in leaves
           if f["end"] >= lo and f["start"] <= hi]
    return sorted(res, key=lambda f: f["start"])


def selected_entry(settings: Settings, target_id: str) -> dict[str, Any]:
    """The approved structure of a target from data/selected/selection_manifest.yaml (Milestone 1)."""
    path = settings.data_dir / "selected" / "selection_manifest.yaml"
    if not path.is_file():
        raise FileNotFoundError(f"{path} not found; run `protease-pockets validate-selection` first")
    entries = yaml.safe_load(path.read_text())["targets"]
    if target_id not in entries:
        raise KeyError(f"target {target_id!r} not in the selection manifest ({sorted(entries)})")
    e = dict(entries[target_id])
    e["cif"] = str(settings.data_dir / "selected" / target_id / f"{e['pdb_id']}.cif")
    return e


def copy_families(ref: dict[str, Any]) -> list[list[str]]:
    """Groups of author chains covering overlapping UniProt ranges (copies of the same protein segment)."""
    al = ref["alignments"]
    parent = {a["chain"]: a["chain"] for a in al}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, a in enumerate(al):
        for b in al[i + 1:]:
            if a["chain"] != b["chain"] and a["db_beg"] <= b["db_end"] and b["db_beg"] <= a["db_end"]:
                parent[find(a["chain"])] = find(b["chain"])
    groups: dict[str, list[str]] = {}
    for c in sorted(parent):
        groups.setdefault(find(c), []).append(c)
    return sorted(groups.values())


def build_plan(settings: Settings, client: HttpClient, cfg: PrepConfig, het: HetGroups, cif: Path,
               target_id: str, accession: str | None = None, ligand: str | None = None,
               chain: str | None = None) -> dict[str, Any]:
    block = cif_facts.read_block(cif)
    meta = cif_facts.header_summary(block)
    refs = cif_facts.unp_references(block)
    ref = cif_facts.choose_reference(refs, accession)
    acc = ref["accession"]
    resp = client.request("GET", UNIPROT_JSON.format(acc=acc))
    ent = parse_entry(resp.json(), acc)
    lo, hi = cif_facts.construct_range(ref)
    chains = mature_chains(ent.chains, lo, hi) if cfg.cleaning.split_mature_chains else []
    notes: list[str] = []
    if cfg.cleaning.split_mature_chains and not chains:
        notes.append("UniProt lists no Chain feature inside the construct; chains are not split")
    ov = cfg.overrides
    lig = ov.ligand or ligand
    families = copy_families(ref)
    copies = None
    if any(len(f) > 1 for f in families):
        if not chain:
            raise ValueError("the entry holds several copies of the protease; the approved chain (selection manifest "
                             "`chain`) is needed to decide which copy is prepared")
        if chain not in cif_facts.target_chains(ref):
            raise ValueError(f"approved chain {chain} is not a protein chain of the entry "
                             f"({cif_facts.target_chains(ref)})")
        copies = {"families": families, "selected_chain": chain}
    cleaning = cfg.cleaning.model_dump()
    if ov.cap_termini is not None:
        cleaning["cap_termini"] = ov.cap_termini
    return {
        "target": target_id,
        "pdb_id": meta["id"],
        "cif": str(cif),
        "cif_sha256": sha256_file(cif),
        "accession": acc,
        "uniprot_retrieved_at": resp.retrieved_at,
        "uniprot_sequence": ent.sequence,
        "residue_map": cif_facts.residue_map(cif, ref),
        "construct": [lo, hi],
        "target_chains": cif_facts.target_chains(ref),
        "copies": copies,
        "approved_chain": chain,
        "manifest_accession": accession,
        "mature_chains": chains,
        "sp_domain": list(ent.sp_domain) if ent.sp_domain else None,
        "triad": ent.triad,
        "triad_candidates": ent.triad_candidates,
        "ligand": lig,
        "ligand_source": "override" if ov.ligand else ("selection manifest" if ligand else "largest unknown het"),
        "het_groups": het.model_dump(),
        "cleaning": cleaning,
        "overrides": ov.applied(),
        "header": {k: meta[k] for k in ("id", "title", "method", "resolution", "r_work", "r_free", "crystal_ph")},
        "notes": notes + list(ent.notes),
    }
