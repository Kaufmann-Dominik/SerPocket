"""Drug-development status of ligands (Phase 1.4).

Classes: ``approved`` / ``clinical`` / ``preclinical`` / ``experimental`` / ``other``.

``approved`` requires (a) ChEMBL max_phase 4 for the exact molecule or a declared stereo/salt variant
**and** (b) a verified regulatory record: an FDA NDA/BLA in Drugs@FDA (openFDA) or a curated EMA EPAR
entry in ``config/curation/drug_status_evidence.yaml``. Without (b) the ligand is never ``approved``;
it is reported as ``clinical`` with an explicit flag. Every class carries evidence URLs and a date.
"""

from __future__ import annotations

import logging
from dataclasses import asdict, dataclass, field
from typing import Any

from .http_cache import HttpClient, HttpError
from .provenance import utc_now

log = logging.getLogger(__name__)

DRUGS_AT_FDA = "https://www.accessdata.fda.gov/scripts/cder/daf/index.cfm?event=overview.process&ApplNo={appl}"
CHEMBL_PAGE = "https://www.ebi.ac.uk/chembl/explore/compound/{cid}"
CTGOV_PAGE = "https://clinicaltrials.gov/study/{nct}"
STATUSES = ("approved", "clinical", "preclinical", "experimental", "other")


@dataclass
class DrugStatus:
    inchikey: str | None
    comp_id: str | None
    status: str
    name: str | None
    identity_match: str | None  # exact / connectivity / None
    chembl_id: str | None
    chembl_max_phase: float | None
    first_approval: int | None
    withdrawn: bool | None
    # True when the compound is documented to act on THIS target (ChEMBL mechanism of action on the
    # target, or experimental activity against it). An approved drug for an unrelated target (e.g. an
    # antibiotic that crystallised in a protease structure) must not earn drug-development credit.
    relevant_to_target: bool = False
    relevance_evidence: list[str] = field(default_factory=list)
    evidence: list[dict[str, str]] = field(default_factory=list)  # {source, url, detail, verified}
    flags: list[str] = field(default_factory=list)
    verified_at: str = field(default_factory=lambda: utc_now()[:10])

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def fda_applications(client: HttpClient, base: str, name: str) -> list[dict]:
    """Original NDA/BLA applications in Drugs@FDA for a generic name (generic ANDAs are ignored)."""
    params = {"search": f'openfda.generic_name:"{name}"', "limit": 100}
    try:
        data = client.get_json(base, params=params)
    except HttpError as exc:
        if exc.status == 404:  # openFDA returns 404 for "no matches"
            return []
        raise
    out = []
    for r in data.get("results", []):
        appl = r.get("application_number", "")
        if appl.startswith(("NDA", "BLA")):
            brands = sorted({p.get("brand_name") for p in r.get("products", []) if p.get("brand_name")})
            out.append({"application_number": appl, "sponsor": r.get("sponsor_name"), "brands": brands})
    return sorted(out, key=lambda a: a["application_number"])


def clinical_trials(client: HttpClient, base: str, name: str, page_size: int = 20) -> list[dict]:
    params = {"query.intr": name, "pageSize": page_size, "fields": "NCTId,Phase,OverallStatus,BriefTitle"}
    try:
        data = client.get_json(base, params=params)
    except HttpError:
        return []
    out = []
    for s in data.get("studies", []):
        ps = s.get("protocolSection", {})
        out.append({"nct": ps.get("identificationModule", {}).get("nctId"),
                    "phases": ps.get("designModule", {}).get("phases", []),
                    "status": ps.get("statusModule", {}).get("overallStatus")})
    return out


def classify(inchikey: str | None, comp_id: str | None, chembl_mol: dict | None, match: str | None,
             fda: list[dict], trials: list[dict], curated: list[dict], has_activity_evidence: bool,
             mechanism_on_target: list[dict] | None = None) -> DrugStatus:
    """Pure decision function (unit-tested)."""
    name = (chembl_mol or {}).get("pref_name")
    phase = (chembl_mol or {}).get("max_phase")
    phase = float(phase) if phase not in (None, "") else None
    ds = DrugStatus(inchikey, comp_id, "other", name, match, (chembl_mol or {}).get("molecule_chembl_id"), phase,
                    (chembl_mol or {}).get("first_approval"), (chembl_mol or {}).get("withdrawn_flag"))
    for m in mechanism_on_target or []:
        ds.relevance_evidence.append(f"ChEMBL mechanism of action on the target: {m.get('mechanism_of_action')} "
                                     f"({m.get('target_chembl_id')})")
    if has_activity_evidence:
        ds.relevance_evidence.append("experimental activity against this target is documented")
    ds.relevant_to_target = bool(ds.relevance_evidence)
    if ds.chembl_id:
        ds.evidence.append({"source": "ChEMBL", "url": CHEMBL_PAGE.format(cid=ds.chembl_id),
                            "detail": f"max_phase={phase}, first_approval={ds.first_approval}", "verified": "api"})
    if match == "connectivity":
        ds.flags.append("drug identity matched at InChIKey connectivity level only (stereo variant)")
    elif match == "protonation":
        ds.flags.append("drug identity matched as protonation-state variant of the CCD component")
    for a in fda:
        ds.evidence.append({"source": "FDA Drugs@FDA", "url": DRUGS_AT_FDA.format(appl=a["application_number"][3:]),
                            "detail": f"{a['application_number']} {', '.join(a['brands'])} ({a['sponsor']})",
                            "verified": "api"})
    for c in curated:
        ds.evidence.append({"source": c.get("source", "curated"), "url": c.get("url", ""),
                            "detail": c.get("detail", ""), "verified": c.get("verification_status", "unverified")})
    for t in trials[:10]:
        ds.evidence.append({"source": "ClinicalTrials.gov", "url": CTGOV_PAGE.format(nct=t["nct"]),
                            "detail": f"{'/'.join(t['phases']) or 'n/a'} {t['status']}", "verified": "api"})

    curated_status = next((c.get("status") for c in curated if c.get("status") in STATUSES
                           and c.get("verification_status") == "verified"), None)
    regulatory = bool(fda) or any(c.get("status") == "approved" and c.get("verification_status") == "verified"
                                  and c.get("source", "").upper().startswith(("EMA", "FDA")) for c in curated)
    if phase is not None and phase >= 4:
        if regulatory:
            ds.status = "approved"
            if ds.withdrawn:
                ds.flags.append("withdrawn from at least one market (ChEMBL withdrawn_flag)")
        else:
            ds.status = "clinical"
            ds.flags.append("ChEMBL max_phase 4 but no FDA/EMA record verified — not classified as approved")
    elif phase is not None and phase >= 0.5:
        ds.status = "clinical"
    elif trials:
        ds.status = "clinical"
        ds.flags.append("ClinicalTrials.gov intervention-name match only (no ChEMBL phase)")
    elif curated_status in ("preclinical", "experimental", "other", "clinical"):
        ds.status = curated_status
    elif has_activity_evidence:
        ds.status = "experimental"
    else:
        ds.status = "other"
    if curated_status == "approved" and not regulatory:
        ds.flags.append("curated 'approved' ignored: no regulatory source")
    if ds.status in ("approved", "clinical", "preclinical") and not ds.relevant_to_target:
        ds.flags.append(f"drug status '{ds.status}' refers to an unrelated target; no documented activity on this "
                        "protease, so it earns no drug-development credit in the score")
    if ds.status == "approved" and not any(e["source"].startswith(("FDA", "EMA")) for e in ds.evidence):
        raise AssertionError("approved without regulatory evidence")  # defensive: must never happen
    return ds
