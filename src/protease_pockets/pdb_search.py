"""RCSB PDB search, metadata retrieval and immutable download (Phase 1, steps 2 and Tier B download).

- Search: RCSB Search API v2 by UniProt accession (not by free-text name), restricted to the
  configured experimental methods.
- Metadata: RCSB Data API (GraphQL) per entry; summarised into a stable candidate record.
- Download: original mmCIF and wwPDB validation XML into ``data/raw/{target}/``. Files are written
  once, set read-only, and recorded with SHA256 in a sidecar and in ``data/raw/MANIFEST.tsv``.
"""

from __future__ import annotations

import csv
import json
import logging
import os
import stat
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable

from .http_cache import HttpClient
from .provenance import sha256_bytes, sha256_file, utc_now

log = logging.getLogger(__name__)

UNIPROT_ACC_ATTR = "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession"
UNIPROT_DB_ATTR = "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_name"

ENTRY_QUERY = """
query($ids: [String!]!) { entries(entry_ids: $ids) {
  rcsb_id
  struct { title }
  struct_keywords { pdbx_keywords text }
  exptl { method }
  rcsb_entry_info { resolution_combined experimental_method polymer_entity_count nonpolymer_entity_count }
  rcsb_accession_info { deposit_date initial_release_date revision_date major_revision minor_revision }
  refine { ls_R_factor_R_free ls_R_factor_R_work ls_d_res_high }
  em_3d_reconstruction { resolution }
  pdbx_vrpt_summary_em { Q_score }
  pdbx_vrpt_summary_geometry { clashscore percent_ramachandran_outliers percent_rotamer_outliers }
  pdbx_vrpt_summary_diffraction { DCC_Rfree percent_RSRZ_outliers }
  rcsb_primary_citation { title journal_abbrev year pdbx_database_id_DOI pdbx_database_id_PubMed rcsb_authors }
  pdbx_deposit_group { group_id group_title group_type }
  rcsb_binding_affinity { comp_id type value unit symbol provenance_code reference_sequence_identity link }
  polymer_entities {
    rcsb_id
    entity_poly { pdbx_seq_one_letter_code_can rcsb_entity_polymer_type pdbx_strand_id rcsb_mutation_count
                  rcsb_sample_sequence_length }
    rcsb_polymer_entity { pdbx_description pdbx_mutation pdbx_number_of_molecules formula_weight }
    rcsb_entity_source_organism { ncbi_scientific_name ncbi_taxonomy_id }
    rcsb_polymer_entity_container_identifiers { entity_id auth_asym_ids asym_ids
      reference_sequence_identifiers { database_name database_accession database_isoform provenance_source } }
    rcsb_polymer_entity_align { reference_database_name reference_database_accession reference_database_isoform
      provenance_source aligned_regions { entity_beg_seq_id ref_beg_seq_id length } }
  }
  nonpolymer_entities {
    rcsb_nonpolymer_entity_container_identifiers { entity_id nonpolymer_comp_id auth_asym_ids asym_ids }
    rcsb_nonpolymer_entity { pdbx_description pdbx_number_of_molecules }
    nonpolymer_comp {
      chem_comp { id name formula formula_weight type pdbx_formal_charge }
      rcsb_chem_comp_descriptor { SMILES SMILES_stereo InChI InChIKey }
      rcsb_chem_comp_info { atom_count atom_count_heavy atom_count_chiral bond_count }
      drugbank { drugbank_info { drugbank_id drug_groups name } }
      pdbx_reference_molecule { prd_id class type name }
      rcsb_chem_comp_related { resource_name resource_accession_code }
    }
    nonpolymer_entity_instances {
      rcsb_nonpolymer_entity_instance_container_identifiers { auth_asym_id auth_seq_id comp_id asym_id }
      rcsb_nonpolymer_instance_validation_score { RSCC RSR completeness average_occupancy Q_score
        is_best_instance intermolecular_clashes ranking_model_fit stereo_outliers }
    }
  }
}}
"""


class ImmutableFileError(RuntimeError):
    """An immutable raw file would change content."""


# --------------------------------------------------------------------------- search


def build_search_query(accession: str, methods: list[str]) -> dict[str, Any]:
    nodes = [
        {"type": "terminal", "service": "text",
         "parameters": {"attribute": UNIPROT_ACC_ATTR, "operator": "exact_match", "value": accession}},
        {"type": "terminal", "service": "text",
         "parameters": {"attribute": UNIPROT_DB_ATTR, "operator": "exact_match", "value": "UniProt"}},
        {"type": "terminal", "service": "text",
         "parameters": {"attribute": "exptl.method", "operator": "in", "value": methods}},
    ]
    return {
        "query": {"type": "group", "logical_operator": "and", "nodes": nodes},
        "return_type": "entry",
        # Hits are sorted locally (parse_search_result) for deterministic output.
        "request_options": {"return_all_hits": True, "results_content_type": ["experimental"]},
    }


def parse_search_result(data: dict | None) -> list[str]:
    if not data:  # RCSB returns HTTP 204 / empty body for zero hits
        return []
    return sorted({hit["identifier"].upper() for hit in data.get("result_set", [])})


def search_entries(client: HttpClient, url: str, accession: str, methods: list[str]) -> list[str]:
    resp = client.request("POST", url, json_body=build_search_query(accession, methods), accept_status=(200, 204))
    return parse_search_result(resp.json() if resp.text.strip() else None)


def fetch_entries(client: HttpClient, url: str, ids: list[str], batch: int = 50) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for i in range(0, len(ids), batch):
        chunk = ids[i : i + batch]
        data = client.post_json(url, {"query": ENTRY_QUERY, "variables": {"ids": chunk}})
        if data.get("errors"):
            raise RuntimeError(f"GraphQL errors for {chunk[:3]}…: {data['errors'][:2]}")
        out.extend(e for e in data["data"]["entries"] if e)
    return sorted(out, key=lambda e: e["rcsb_id"])


# --------------------------------------------------------------------------- summarise


def _first(seq: Any) -> Any:
    return seq[0] if isinstance(seq, list) and seq else None


def summarise_entry(entry: dict[str, Any], target_accessions: Iterable[str]) -> dict[str, Any]:
    """Flatten a GraphQL entry into a stable candidate record (pure function, unit-tested)."""
    accs = set(target_accessions)
    info = entry.get("rcsb_entry_info") or {}
    acc_info = entry.get("rcsb_accession_info") or {}
    refine = _first(entry.get("refine")) or {}
    geom = _first(entry.get("pdbx_vrpt_summary_geometry")) or {}
    diff = _first(entry.get("pdbx_vrpt_summary_diffraction")) or {}
    em_val = _first(entry.get("pdbx_vrpt_summary_em")) or {}
    cit = entry.get("rcsb_primary_citation") or {}
    kw = entry.get("struct_keywords") or {}
    methods = [m["method"] for m in entry.get("exptl") or []]

    polymers = []
    for pe in entry.get("polymer_entities") or []:
        ids = pe.get("rcsb_polymer_entity_container_identifiers") or {}
        refs = ids.get("reference_sequence_identifiers") or []
        uniprot = sorted({r["database_accession"] for r in refs
                          if r and r.get("database_name") == "UniProt" and r.get("database_accession")})
        isoforms = sorted({r["database_isoform"] for r in refs if r and r.get("database_isoform")})
        aligns = [
            {"accession": a.get("reference_database_accession"), "isoform": a.get("reference_database_isoform"),
             "regions": [(r["entity_beg_seq_id"], r["ref_beg_seq_id"], r["length"]) for r in a.get("aligned_regions") or []]}
            for a in pe.get("rcsb_polymer_entity_align") or [] if a.get("reference_database_name") == "UniProt"
        ]
        poly = pe.get("entity_poly") or {}
        rpe = pe.get("rcsb_polymer_entity") or {}
        orgs = sorted({o["ncbi_scientific_name"] for o in pe.get("rcsb_entity_source_organism") or []
                       if o and o.get("ncbi_scientific_name")})
        polymers.append({
            "entity_id": ids.get("entity_id"),
            "description": rpe.get("pdbx_description"),
            "auth_chains": ids.get("auth_asym_ids") or [],
            "label_chains": ids.get("asym_ids") or [],
            "polymer_type": poly.get("rcsb_entity_polymer_type"),
            "sequence": poly.get("pdbx_seq_one_letter_code_can") or "",
            "length": poly.get("rcsb_sample_sequence_length"),
            "mutation_count": poly.get("rcsb_mutation_count"),
            "mutation": rpe.get("pdbx_mutation"),
            "organisms": orgs,
            "uniprot": uniprot,
            "uniprot_isoforms": isoforms,
            "uniprot_alignments": aligns,
            "is_target": bool(accs & set(uniprot)),
        })

    nonpolymers = []
    for ne in entry.get("nonpolymer_entities") or []:
        ids = ne.get("rcsb_nonpolymer_entity_container_identifiers") or {}
        comp = ne.get("nonpolymer_comp") or {}
        cc = comp.get("chem_comp") or {}
        desc = comp.get("rcsb_chem_comp_descriptor") or {}
        cinfo = comp.get("rcsb_chem_comp_info") or {}
        db = (comp.get("drugbank") or {}).get("drugbank_info") or {}
        prd = comp.get("pdbx_reference_molecule") or {}
        related = comp.get("rcsb_chem_comp_related") or []
        instances = []
        for inst in ne.get("nonpolymer_entity_instances") or []:
            iid = inst.get("rcsb_nonpolymer_entity_instance_container_identifiers") or {}
            val = _first(inst.get("rcsb_nonpolymer_instance_validation_score")) or {}
            instances.append({"auth_chain": iid.get("auth_asym_id"), "auth_seq_id": iid.get("auth_seq_id"),
                              "label_asym_id": iid.get("asym_id"), **{f"val_{k}": v for k, v in val.items()}})
        nonpolymers.append({
            "entity_id": ids.get("entity_id"),
            "comp_id": ids.get("nonpolymer_comp_id") or cc.get("id"),
            "name": cc.get("name"),
            "formula": cc.get("formula"),
            "formula_weight": cc.get("formula_weight"),
            "chem_comp_type": cc.get("type"),
            "formal_charge": cc.get("pdbx_formal_charge"),
            "smiles": desc.get("SMILES"),
            "smiles_stereo": desc.get("SMILES_stereo"),
            "inchi": desc.get("InChI"),
            "inchikey": desc.get("InChIKey"),
            "heavy_atoms": cinfo.get("atom_count_heavy"),
            "chiral_atoms": cinfo.get("atom_count_chiral"),
            "drugbank_id": db.get("drugbank_id"),
            "drugbank_groups": db.get("drug_groups"),
            "drugbank_name": db.get("name"),
            "bird_prd_id": prd.get("prd_id"),
            "bird_class": prd.get("class"),
            "bird_type": prd.get("type"),
            "related": sorted({f"{r.get('resource_name')}:{r.get('resource_accession_code')}" for r in related if r}),
            "instances": instances,
        })

    em_res = _first([r.get("resolution") for r in entry.get("em_3d_reconstruction") or [] if r.get("resolution")])
    resolution = _first(info.get("resolution_combined"))
    return {
        "pdb_id": entry["rcsb_id"].upper(),
        "title": (entry.get("struct") or {}).get("title"),
        "keywords": kw.get("text"),
        "keywords_class": kw.get("pdbx_keywords"),
        "methods": methods,
        "method": info.get("experimental_method"),
        "resolution": resolution if resolution is not None else em_res,
        "rfree": refine.get("ls_R_factor_R_free"),
        "rwork": refine.get("ls_R_factor_R_work"),
        "dcc_rfree": diff.get("DCC_Rfree"),
        "percent_rsrz_outliers": diff.get("percent_RSRZ_outliers"),
        "clashscore": geom.get("clashscore"),
        "percent_rama_outliers": geom.get("percent_ramachandran_outliers"),
        "percent_rotamer_outliers": geom.get("percent_rotamer_outliers"),
        "em_q_score": em_val.get("Q_score"),
        "deposit_date": (acc_info.get("deposit_date") or "")[:10],
        "release_date": (acc_info.get("initial_release_date") or "")[:10],
        "revision_date": (acc_info.get("revision_date") or "")[:10],
        "revision": f"{acc_info.get('major_revision')}.{acc_info.get('minor_revision')}",
        "citation": {
            "title": cit.get("title"), "journal": cit.get("journal_abbrev"), "year": cit.get("year"),
            "doi": cit.get("pdbx_database_id_DOI"), "pmid": cit.get("pdbx_database_id_PubMed"),
            "authors": cit.get("rcsb_authors") or [],
        },
        "deposit_groups": [{"id": g.get("group_id"), "title": g.get("group_title"), "type": g.get("group_type")}
                           for g in entry.get("pdbx_deposit_group") or []],
        "binding_affinity": sorted(entry.get("rcsb_binding_affinity") or [],
                                   key=lambda a: (str(a.get("comp_id")), str(a.get("type")), float(a.get("value") or 0),
                                                 str(a.get("provenance_code")))),
        "polymers": polymers,
        "nonpolymers": nonpolymers,
    }


# --------------------------------------------------------------------------- download


@dataclass
class RawFile:
    path: Path
    url: str
    sha256: str
    size: int
    downloaded_at: str
    revision: str | None


MANIFEST_FIELDS = ["path", "sha256", "bytes", "url", "downloaded_at", "rcsb_revision"]


def _meta_path(path: Path) -> Path:
    return path.with_name(path.name + ".meta.json")


def store_immutable(path: Path, content: bytes, url: str, downloaded_at: str, revision: str | None) -> RawFile:
    """Write ``content`` once. An existing file must have identical content (else ImmutableFileError)."""
    digest = sha256_bytes(content)
    if path.exists():
        existing = sha256_file(path)
        if existing != digest:
            raise ImmutableFileError(
                f"{path} exists with sha256 {existing[:12]}…, refusing to replace with {digest[:12]}… "
                "(raw files are immutable; the RCSB entry may have been revised)")
        meta = json.loads(_meta_path(path).read_text()) if _meta_path(path).is_file() else {}
        return RawFile(path, meta.get("url", url), digest, path.stat().st_size,
                       meta.get("downloaded_at", downloaded_at), meta.get("rcsb_revision", revision))
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_bytes(content)
    os.replace(tmp, path)
    os.chmod(path, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)
    meta = {"url": url, "sha256": digest, "bytes": len(content), "downloaded_at": downloaded_at,
            "rcsb_revision": revision}
    _meta_path(path).write_text(json.dumps(meta, indent=2, sort_keys=True) + "\n")
    return RawFile(path, url, digest, len(content), downloaded_at, revision)


def verify_raw(path: Path) -> bool:
    meta = _meta_path(path)
    if not path.is_file() or not meta.is_file():
        return False
    return sha256_file(path) == json.loads(meta.read_text())["sha256"]


def update_manifest(manifest: Path, project_root: Path, files: Iterable[RawFile]) -> None:
    rows: dict[str, dict[str, str]] = {}
    if manifest.is_file():
        with open(manifest, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                rows[row["path"]] = row
    for f in files:
        rel = str(f.path.resolve().relative_to(project_root))
        rows[rel] = {"path": rel, "sha256": f.sha256, "bytes": str(f.size), "url": f.url,
                     "downloaded_at": f.downloaded_at, "rcsb_revision": f.revision or ""}
    manifest.parent.mkdir(parents=True, exist_ok=True)
    with open(manifest, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for key in sorted(rows):
            w.writerow(rows[key])


def download_entry(client: HttpClient, endpoints: dict[str, str], raw_dir: Path, pdb_id: str,
                   revision: str | None) -> dict[str, RawFile | None]:
    """Download mmCIF (required) and validation XML (optional) for one entry."""
    pdb_id = pdb_id.upper()
    out: dict[str, RawFile | None] = {}
    cif_path = raw_dir / f"{pdb_id}.cif"
    cif_url = endpoints["rcsb_mmcif"].format(pdb_id=pdb_id)
    if cif_path.exists() and verify_raw(cif_path):
        meta = json.loads(_meta_path(cif_path).read_text())
        out["mmcif"] = RawFile(cif_path, meta["url"], meta["sha256"], meta["bytes"], meta["downloaded_at"],
                               meta.get("rcsb_revision"))
    else:
        content, when = client.download(cif_url, cif_path)
        out["mmcif"] = store_immutable(cif_path, content, cif_url, when, revision)

    low = pdb_id.lower()
    val_path = raw_dir / f"{pdb_id}_validation.xml.gz"
    val_url = endpoints["rcsb_validation_xml"].format(mid=low[1:3], pdb_id_lower=low)
    if val_path.exists() and verify_raw(val_path):
        meta = json.loads(_meta_path(val_path).read_text())
        out["validation"] = RawFile(val_path, meta["url"], meta["sha256"], meta["bytes"], meta["downloaded_at"],
                                    meta.get("rcsb_revision"))
    else:
        try:
            content, when = client.download(val_url, val_path)
            out["validation"] = store_immutable(val_path, content, val_url, when, revision)
        except Exception as exc:  # noqa: BLE001 - validation report is optional (e.g. very old entries)
            log.warning("%s: validation report unavailable (%s)", pdb_id, exc)
            out["validation"] = None
    return out


def now() -> str:
    return utc_now()
