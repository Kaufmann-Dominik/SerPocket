"""Thin ChEMBL REST client (cached through HttpClient).

Used for molecule identity (by standard InChIKey), development phase, activities against the target
(matched by UniProt accession), and the source documents (DOI/PMID) of each activity.
"""

from __future__ import annotations

import logging
from typing import Any, Iterable

from .http_cache import HttpClient, HttpError

log = logging.getLogger(__name__)

MOLECULE_FIELDS = "molecule_chembl_id,pref_name,max_phase,first_approval,withdrawn_flag,molecule_type," \
                  "molecule_structures,molecule_hierarchy,molecule_synonyms"
ACTIVITY_TYPES = ("Ki", "Kd", "IC50", "Kinact", "kinact", "Kinact/Ki", "kinact/Ki", "k_inact/K_i", "Kobs/[I]",
                  "kobs/[I]", "Kon", "Kass")


class ChemblClient:
    def __init__(self, client: HttpClient, base: str):
        self.c = client
        self.base = base.rstrip("/")
        self.release: str | None = None

    def status(self) -> dict[str, Any]:
        data = self.c.get_json(f"{self.base}/status.json")
        self.release = data.get("chembl_db_version")
        return data

    def _paged(self, path: str, params: dict[str, Any], key: str, limit: int = 1000) -> list[dict]:
        out: list[dict] = []
        offset = 0
        while True:
            p = {**params, "limit": limit, "offset": offset}
            data = self.c.get_json(f"{self.base}/{path}", params=p)
            items = data.get(key, [])
            out.extend(items)
            meta = data.get("page_meta") or {}
            if not meta.get("next") or not items:
                return out
            offset += len(items)

    # ------------------------------------------------------------------ molecules
    def molecules_by_inchikey(self, keys: Iterable[str], chunk: int = 40) -> dict[str, dict]:
        keys = sorted({k for k in keys if k})
        out: dict[str, dict] = {}
        for i in range(0, len(keys), chunk):
            part = keys[i : i + chunk]
            mols = self._paged("molecule.json", {"molecule_structures__standard_inchi_key__in": ",".join(part),
                                                 "only": MOLECULE_FIELDS}, "molecules")
            for m in mols:
                k = ((m.get("molecule_structures") or {}).get("standard_inchi_key"))
                if k:
                    out[k] = m
        return out

    def molecules_by_id(self, chembl_ids: Iterable[str], chunk: int = 40) -> dict[str, dict]:
        ids = sorted({i for i in chembl_ids if i})
        out: dict[str, dict] = {}
        for i in range(0, len(ids), chunk):
            for m in self._paged("molecule.json", {"molecule_chembl_id__in": ",".join(ids[i:i + chunk]),
                                                   "only": MOLECULE_FIELDS}, "molecules"):
                out[m["molecule_chembl_id"]] = m
        return out

    def resolve_ligands(self, keys: Iterable[str], crossrefs: dict[str, set[str]]) -> dict[str, tuple[dict, str]]:
        """InChIKey → (ChEMBL molecule, match) using only batch requests.

        1. exact standard InChIKey;
        2. protonation variant: CCD components are often deposited charged (e.g. protonated amidines,
           InChIKey suffix ``-O``) while ChEMBL stores the neutral parent (``-N``);
        3. ChEMBL IDs cross-referenced by RCSB, accepted only if the InChIKeys agree at least in the
           connectivity block.
        """
        from .affinity_search import identity_match

        keys = sorted({k for k in keys if k})
        found: dict[str, tuple[dict, str]] = {k: (m, "exact") for k, m in self.molecules_by_inchikey(keys).items()}
        neutral = {k[:-1] + "N": k for k in keys if k not in found and not k.endswith("N")}
        for nk, m in self.molecules_by_inchikey(neutral).items():
            found[neutral[nk]] = (m, "protonation")
        pending = {k: ids for k, ids in crossrefs.items() if k in keys and k not in found and ids}
        mols = self.molecules_by_id({i for ids in pending.values() for i in ids})
        for k, ids in sorted(pending.items()):
            for cid in sorted(ids):
                m = mols.get(cid)
                mk = (m or {}).get("molecule_structures", {}) or {}
                match = identity_match(mk.get("standard_inchi_key"), k)
                if m and match in ("exact", "protonation", "connectivity"):
                    found[k] = (m, match)
                    break
        return found

    def molecules_by_connectivity(self, inchikey: str) -> list[dict]:
        """Molecules sharing the InChIKey connectivity block (stereo/protonation variants)."""
        block = inchikey.split("-")[0]
        return self._paged("molecule.json", {"molecule_structures__standard_inchi_key__startswith": block,
                                             "only": MOLECULE_FIELDS}, "molecules")

    def molecule(self, chembl_id: str) -> dict | None:
        try:
            return self.c.get_json(f"{self.base}/molecule/{chembl_id}.json")
        except HttpError:
            return None

    def molecule_family(self, chembl_id: str) -> list[str]:
        """Parent and its salt forms (molecule_hierarchy), so activities on salts are found too."""
        data = self._paged("molecule_form.json", {"parent_chembl_id": chembl_id}, "molecule_forms")
        ids = {chembl_id} | {d["molecule_chembl_id"] for d in data}
        return sorted(ids)

    # ------------------------------------------------------------------ targets & activities
    def targets_for_uniprot(self, accession: str) -> list[dict]:
        tg = self._paged("target.json", {"target_components__accession": accession,
                                         "only": "target_chembl_id,pref_name,target_type,organism"}, "targets")
        return [t for t in tg if t.get("target_type") == "SINGLE PROTEIN"]

    def activities(self, molecule_ids: Iterable[str], target_ids: Iterable[str]) -> list[dict]:
        mids, tids = sorted(set(molecule_ids)), sorted(set(target_ids))
        if not mids or not tids:
            return []
        return self._paged("activity.json", {
            "molecule_chembl_id__in": ",".join(mids), "target_chembl_id__in": ",".join(tids),
            "only": "activity_id,assay_chembl_id,assay_description,assay_type,document_chembl_id,"
                    "molecule_chembl_id,target_chembl_id,target_organism,standard_type,standard_relation,"
                    "standard_value,standard_units,type,relation,value,units,pchembl_value,data_validity_comment,"
                    "activity_comment,src_id,document_year,canonical_smiles,activity_properties"}, "activities")

    def document(self, doc_id: str) -> dict:
        try:
            d = self.c.get_json(f"{self.base}/document/{doc_id}.json")
        except HttpError:
            return {}
        return {k: d.get(k) for k in ("document_chembl_id", "doi", "pubmed_id", "title", "journal", "year",
                                      "doc_type", "src_id")}

    def assay(self, assay_id: str) -> dict:
        try:
            d = self.c.get_json(f"{self.base}/assay/{assay_id}.json")
        except HttpError:
            return {}
        return {k: d.get(k) for k in ("assay_chembl_id", "description", "assay_type", "assay_organism",
                                      "assay_parameters", "bao_format", "confidence_score")}

    # ------------------------------------------------------------------ drug annotations
    def mechanisms(self, chembl_id: str) -> list[dict]:
        return self._paged("mechanism.json", {"molecule_chembl_id": chembl_id}, "mechanisms")

    def indications(self, chembl_id: str) -> list[dict]:
        return self._paged("drug_indication.json", {"molecule_chembl_id": chembl_id}, "drug_indications")
