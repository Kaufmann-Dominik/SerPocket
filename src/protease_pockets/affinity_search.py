"""Experimental binding-affinity evidence (Phase 1.5).

Sources, in this order: RCSB binding-affinity annotations of the entry, ChEMBL activities against the
target accession, BindingDB (by PDB entry), and literature values curated in
``config/curation/affinity_evidence.yaml``.

Rules enforced here:

- Identity is matched by InChIKey: ``exact`` (full key), ``protonation`` (first two blocks: same compound,
  different protonation state), ``connectivity`` (first block only: stereo variant) — everything else is an
  analogue and is never transferred.
- Units are normalised to nM only for Ki/Kd/IC50; the original value, unit and relation are kept.
- IC50 is never converted to Ki. Covalent kinetic parameters (kinact, kinact/Ki) stay separate.
- Confidence: ``direct`` (exact ligand, intended target) / ``qualified`` (variant ligand, other species,
  database validity comment, or assay caveats) / ``uncertain``.
"""

from __future__ import annotations

import logging
import math
import re
from dataclasses import asdict, dataclass, field
from typing import Any

log = logging.getLogger(__name__)

UNIT_TO_NM = {"pm": 1e-3, "nm": 1.0, "um": 1e3, "µm": 1e3, "μm": 1e3, "mm": 1e6, "m": 1e9}
EQUILIBRIUM_TYPES = {"ki": "Ki", "kd": "Kd", "ic50": "IC50"}
KINETIC_TYPES = {"kinact": "kinact", "kinact/ki": "kinact/Ki", "k_inact/k_i": "kinact/Ki",
                 "kobs/[i]": "kobs/[I]", "kon": "kon", "kass": "kass"}


@dataclass
class AffinityRecord:
    inchikey: str | None
    comp_id: str | None
    pdb_id: str | None
    target_accession: str
    target_name: str | None
    species: str | None
    measurement: str  # Ki / Kd / IC50 / kinact / kinact/Ki ...
    relation: str  # = < > ~ <= >=
    value: float | None
    unit: str | None
    value_nM: float | None  # only for Ki/Kd/IC50
    assay: str | None
    conditions: str | None
    reference_doi: str | None
    reference_pmid: str | None
    database_record: str | None
    source: str  # RCSB / ChEMBL / BindingDB / literature
    identity_match: str  # exact / connectivity / analogue
    confidence: str  # direct / qualified / uncertain
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def normalise_type(raw: str | None) -> str | None:
    if not raw:
        return None
    key = raw.strip().lower().replace(" ", "")
    if key in EQUILIBRIUM_TYPES:
        return EQUILIBRIUM_TYPES[key]
    if key in KINETIC_TYPES:
        return KINETIC_TYPES[key]
    if key in ("pki", "pkd", "pic50"):
        return "p" + EQUILIBRIUM_TYPES[key[1:]]
    return None


def to_nM(value: float | None, unit: str | None, measurement: str) -> float | None:
    """Convert Ki/Kd/IC50 to nM. p-values (pKi …) are converted from -log10(M). Others → None."""
    if value is None:
        return None
    if measurement.startswith("p") and measurement[1:] in EQUILIBRIUM_TYPES.values():
        return 10 ** (9 - value)
    if measurement not in EQUILIBRIUM_TYPES.values() or not unit:
        return None
    u = unit.strip().lower().replace("micromolar", "um").replace("nanomolar", "nm").replace("μ", "µ")
    u = {"µm": "um"}.get(u, u)
    factor = UNIT_TO_NM.get(u)
    return value * factor if factor is not None else None


def identity_match(query_key: str | None, ligand_key: str | None) -> str:
    if not query_key or not ligand_key:
        return "unknown"
    if query_key == ligand_key:
        return "exact"
    if query_key.split("-")[:2] == ligand_key.split("-")[:2]:
        return "protonation"  # same skeleton and stereo; only the protonation layer differs
    if query_key.split("-")[0] == ligand_key.split("-")[0]:
        return "connectivity"
    return "analogue"


def confidence_for(match: str, same_target: bool, caveats: list[str]) -> str:
    if match in ("exact", "protonation") and same_target and not caveats:
        return "direct"
    if match in ("exact", "protonation", "connectivity") and (same_target or caveats):
        return "qualified"
    return "uncertain"


# --------------------------------------------------------------------------- RCSB


def from_rcsb(entry: dict, comp_id: str, inchikey: str | None, accession: str) -> list[AffinityRecord]:
    out = []
    for a in entry.get("binding_affinity", []):
        if a.get("comp_id") != comp_id:
            continue
        mtype = normalise_type(a.get("type"))
        if not mtype:
            continue
        caveats = []
        ident = a.get("reference_sequence_identity")
        same_target = ident is None or ident >= 95
        if ident is not None and ident < 95:
            caveats.append(f"measured on a sequence with {ident}% identity to the PDB entity")
        value = float(a["value"]) if a.get("value") is not None else None
        rec = AffinityRecord(
            inchikey=inchikey, comp_id=comp_id, pdb_id=entry["pdb_id"], target_accession=accession, target_name=None,
            species=None, measurement=mtype, relation=a.get("symbol") or "=", value=value, unit=a.get("unit"),
            value_nM=to_nM(value, a.get("unit"), mtype), assay=None, conditions=None, reference_doi=None,
            reference_pmid=None, database_record=a.get("link"), source=f"RCSB ({a.get('provenance_code')})",
            identity_match="exact", confidence="", notes=caveats)
        rec.confidence = "direct" if not caveats else "qualified"
        if mtype == "IC50":
            rec.notes.append("IC50 is assay-dependent; not converted to Ki")
        out.append(rec)
    return out


# --------------------------------------------------------------------------- ChEMBL


def _conditions(act: dict) -> str | None:
    props = act.get("activity_properties") or []
    bits = [f"{p.get('standard_type') or p.get('type')}={p.get('standard_value') or p.get('value')}"
            f"{(' ' + p['standard_units']) if p.get('standard_units') else ''}" for p in props if p]
    return "; ".join(bits) or None


def from_chembl(activities: list[dict], docs: dict[str, dict], ligand_key: str, chembl_keys: dict[str, str],
                accession: str, target_names: dict[str, str], expected_species: str) -> list[AffinityRecord]:
    out = []
    for act in activities:
        mtype = normalise_type(act.get("standard_type") or act.get("type"))
        if not mtype:
            continue
        mol_key = chembl_keys.get(act.get("molecule_chembl_id"))
        match = identity_match(mol_key, ligand_key)
        if match in ("analogue", "unknown"):
            continue
        caveats = []
        species = act.get("target_organism")
        if species and species != expected_species:
            caveats.append(f"species mismatch: measured on {species}")
        if act.get("data_validity_comment"):
            caveats.append(f"ChEMBL validity comment: {act['data_validity_comment']}")
        if match == "connectivity":
            caveats.append("ligand is a stereo/protonation/salt variant of the co-crystallised ligand")
        value = act.get("standard_value")
        value = float(value) if value not in (None, "") else None
        doc = docs.get(act.get("document_chembl_id"), {})
        rec = AffinityRecord(
            inchikey=ligand_key, comp_id=None, pdb_id=None, target_accession=accession,
            target_name=target_names.get(act.get("target_chembl_id")), species=species, measurement=mtype,
            relation=act.get("standard_relation") or "=", value=value, unit=act.get("standard_units"),
            value_nM=to_nM(value, act.get("standard_units"), mtype), assay=act.get("assay_description"),
            conditions=_conditions(act), reference_doi=doc.get("doi"),
            reference_pmid=str(doc["pubmed_id"]) if doc.get("pubmed_id") else None,
            database_record=f"https://www.ebi.ac.uk/chembl/activity_report_card/{act.get('activity_id')}/"
            if act.get("activity_id") else None,
            source="ChEMBL", identity_match=match, confidence="", notes=caveats)
        rec.confidence = confidence_for(match, not any(c.startswith("species") for c in caveats), caveats)
        if mtype == "IC50":
            rec.notes.append("IC50 is assay-dependent; not converted to Ki")
        out.append(rec)
    return out


# --------------------------------------------------------------------------- BindingDB


def from_bindingdb(data: dict, ligand_key: str, accession: str, target_name_hint: str | None,
                   pdb_id: str) -> tuple[list[AffinityRecord], int]:
    """BindingDB getLigandsByPDBs returns a whole analogue series; keep exact/connectivity matches only."""
    try:
        from rdkit import Chem, RDLogger

        RDLogger.DisableLog("rdApp.*")
    except ImportError:  # pragma: no cover
        return [], 0
    resp = data.get("getLindsByPDBsResponse") or data.get("getLigandsByPDBsResponse") or {}
    affs = resp.get("affinities") or []
    if isinstance(affs, dict):
        affs = [affs]
    out, n_analogues = [], 0
    for a in affs:
        mol = Chem.MolFromSmiles(a.get("smile") or "")
        if mol is None:
            continue
        match = identity_match(Chem.MolToInchiKey(mol), ligand_key)
        if match not in ("exact", "protonation", "connectivity"):
            n_analogues += 1
            continue
        mtype = normalise_type(a.get("affinity_type"))
        raw = (a.get("affinity") or "").strip()
        m = re.match(r"^([<>~=]*)\s*([0-9.eE+-]+)$", raw)
        if not mtype or not m:
            continue
        value = float(m.group(2))
        caveats = [] if match in ("exact", "protonation") else \
            ["ligand is a stereo variant of the co-crystallised ligand"]
        rec = AffinityRecord(
            inchikey=ligand_key, comp_id=None, pdb_id=pdb_id, target_accession=accession,
            target_name=a.get("query") or target_name_hint, species=None, measurement=mtype,
            relation=m.group(1) or "=", value=value, unit="nM", value_nM=to_nM(value, "nM", mtype), assay=None,
            conditions=None, reference_doi=a.get("doi"), reference_pmid=a.get("pmid"),
            database_record=f"https://www.bindingdb.org/rwd/bind/chemsearch/marvin/MolStructure.jsp?monomerid={a.get('monomerid')}",
            source="BindingDB", identity_match=match, confidence="", notes=caveats + ["target species not stated by the API"])
        rec.confidence = "qualified"
        out.append(rec)
    return out, n_analogues


# --------------------------------------------------------------------------- literature


def from_curation(entries: list[dict] | None, ligand_key: str | None, comp_id: str | None,
                  accession: str) -> list[AffinityRecord]:
    """Literature values curated in config/curation/affinity_evidence.yaml (with DOI and verbatim quote)."""
    out = []
    for e in entries or []:
        if e.get("target_accession") != accession:
            continue
        key_ok = ligand_key and e.get("inchikey") and \
            identity_match(e["inchikey"], ligand_key) in ("exact", "protonation", "connectivity")
        comp_ok = comp_id and e.get("comp_id") == comp_id
        if not (key_ok or comp_ok):
            continue
        mtype = normalise_type(e.get("measurement")) or e.get("measurement")
        value = e.get("value")
        notes = list(e.get("notes") or [])
        status = e.get("verification_status", "needs_human_verification")
        if status != "verified":
            notes.append(f"curation status: {status}")
        rec = AffinityRecord(
            inchikey=e.get("inchikey") or ligand_key, comp_id=e.get("comp_id") or comp_id, pdb_id=e.get("pdb_id"),
            target_accession=accession, target_name=e.get("target_name"), species=e.get("species"),
            measurement=mtype, relation=e.get("relation", "="), value=value, unit=e.get("unit"),
            value_nM=to_nM(value, e.get("unit"), mtype) if value is not None else None, assay=e.get("assay"),
            conditions=e.get("conditions"), reference_doi=e.get("doi"),
            reference_pmid=str(e["pmid"]) if e.get("pmid") else None, database_record=e.get("source_url"),
            source="literature", identity_match=e.get("identity_match", "exact"),
            confidence=e.get("confidence", "qualified"), notes=notes)
        out.append(rec)
    return out


def best_affinity_class(records: list[AffinityRecord]) -> str:
    """Best available evidence class for scoring: direct_ki_kd > direct_ic50 / direct_kinetic > qualified > ..."""
    if not records:
        return "missing"
    order = []
    for r in records:
        if r.confidence == "direct":
            if r.measurement in ("Ki", "Kd"):
                order.append(0)
            elif r.measurement in ("IC50",):
                order.append(1)
            elif r.measurement in ("kinact/Ki", "kinact"):
                order.append(2)
            else:
                order.append(3)
        elif r.confidence == "qualified":
            order.append(3)
        else:
            order.append(4)
    return ["direct_ki_kd", "direct_ic50", "direct_kinetic", "qualified", "uncertain"][min(order)]


def summarise_value(records: list[AffinityRecord]) -> str | None:
    """Compact human-readable summary of the best record(s) (for reports)."""
    if not records:
        return None
    best_cls = best_affinity_class(records)
    def rank(r):
        return (0 if r.confidence == "direct" else 1, {"Ki": 0, "Kd": 1, "IC50": 2}.get(r.measurement, 3),
                r.value_nM if r.value_nM is not None and not math.isnan(r.value_nM) else 1e30)
    r = sorted(records, key=rank)[0]
    val = f"{r.relation if r.relation != '=' else ''}{r.value:g} {r.unit}" if r.value is not None else "n/a"
    return f"{r.measurement} {val} ({r.source}, {r.confidence}; class {best_cls})"
