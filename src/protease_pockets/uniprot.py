"""UniProt target resolution (Phase 1, step 1).

Resolves each configured accession into sequence-derived facts used later by the identity and
activation checks: mature catalytic-chain start, Peptidase S1 domain, catalytic-triad candidates,
disulfides and isoform sequences. Nothing here is hand-typed; everything comes from UniProt.
"""

from __future__ import annotations

import logging
from dataclasses import asdict, dataclass, field
from typing import Any

from .config import Settings, Target
from .http_cache import HttpClient, HttpError

log = logging.getLogger(__name__)

UNIPROT_JSON = "https://rest.uniprot.org/uniprotkb/{acc}.json"
UNIPROT_FASTA = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"

TRIAD_TYPES = {"H": "His57", "D": "Asp102", "S": "Ser195"}


@dataclass
class ResolvedEntity:
    accession: str
    isoform: str
    entry_name: str
    protein_name: str
    organism: str
    taxon_id: int
    reviewed: bool
    sequence: str
    sp_domain: tuple[int, int] | None
    mature_start: int | None  # first residue of the mature catalytic chain (Ile16 equivalent)
    mature_start_residue: str | None
    chains: list[dict[str, Any]]
    triad_candidates: dict[str, list[int]]  # "H"/"D"/"S" -> UniProt positions
    triad: dict[str, int | None]  # unique choice or None if ambiguous
    triad_ambiguous: bool
    asp194: int | None  # residue preceding the catalytic Ser (GDSGGP motif)
    disulfides: list[tuple[int, int]]
    isoforms: dict[str, str] = field(default_factory=dict)  # isoform id -> name
    isoform_sequences: dict[str, str] = field(default_factory=dict)
    retrieved_at: str = ""
    notes: list[str] = field(default_factory=list)

    @property
    def sp_domain_sequence(self) -> str:
        if not self.sp_domain:
            return ""
        return self.sequence[self.sp_domain[0] - 1 : self.sp_domain[1]]

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["sp_domain_sequence"] = self.sp_domain_sequence
        return d


def _feature_range(f: dict) -> tuple[int, int] | None:
    try:
        return int(f["location"]["start"]["value"]), int(f["location"]["end"]["value"])
    except (KeyError, TypeError, ValueError):
        return None


def parse_fasta(text: str) -> str:
    return "".join(line.strip() for line in text.splitlines() if line and not line.startswith(">"))


def parse_entry(data: dict, isoform: str, retrieved_at: str = "") -> ResolvedEntity:
    """Turn a UniProt JSON entry into a ResolvedEntity (pure function, unit-tested)."""
    acc = data["primaryAccession"]
    seq = data["sequence"]["value"]
    notes: list[str] = []
    feats = data.get("features", [])

    domains = [(_feature_range(f), f.get("description", "")) for f in feats if f["type"] == "Domain"]
    sp = [rng for rng, desc in domains if rng and desc.startswith("Peptidase S1")]
    sp_domain = sp[0] if sp else None
    if len(sp) > 1:
        notes.append(f"{len(sp)} Peptidase S1 domains annotated; first used")

    chains = [{"description": f.get("description", ""), "start": r[0], "end": r[1]}
              for f in feats if f["type"] == "Chain" and (r := _feature_range(f))]

    mature_start = None
    if sp_domain:
        # Mature catalytic chain = the Chain feature that contains the domain start and starts
        # latest (e.g. FXa: "Activated factor Xa heavy chain" 235, not the precursor chain 41).
        containing = [c for c in chains if c["start"] <= sp_domain[0] <= c["end"]]
        if containing:
            mature_start = max(c["start"] for c in containing)
        else:
            notes.append("no Chain feature contains the Peptidase S1 domain start")

    candidates: dict[str, list[int]] = {"H": [], "D": [], "S": []}
    for f in feats:
        if f["type"] != "Active site":
            continue
        rng = _feature_range(f)
        if not rng:
            continue
        pos = rng[0]
        aa = seq[pos - 1] if 0 < pos <= len(seq) else "?"
        in_domain = sp_domain is None or sp_domain[0] <= pos <= sp_domain[1]
        if aa in candidates and in_domain:
            candidates[aa].append(pos)
        else:
            notes.append(f"active-site annotation {pos} ({aa}) ignored: not H/D/S in the Peptidase S1 domain "
                         "(likely an isoform-specific position)")
    triad = {k: (v[0] if len(v) == 1 else None) for k, v in candidates.items()}
    ambiguous = any(len(v) != 1 for v in candidates.values())
    if ambiguous:
        notes.append(f"catalytic triad ambiguous from sequence ({candidates}); resolved geometrically per structure")

    asp194 = None
    ser = triad.get("S")
    if ser and ser >= 2 and seq[ser - 2] == "D":
        asp194 = ser - 1
    elif ser:
        notes.append("residue preceding catalytic Ser is not Asp; Ile16–Asp194 salt-bridge check unavailable")

    disulfides = []
    for f in feats:
        if f["type"] == "Disulfide bond" and (r := _feature_range(f)) and r[0] != r[1]:
            disulfides.append(r)

    isoforms: dict[str, str] = {}
    for c in data.get("comments", []):
        if c.get("commentType") == "ALTERNATIVE PRODUCTS":
            for iso in c.get("isoforms", []):
                for iid in iso.get("isoformIds", []):
                    isoforms[iid] = iso.get("name", {}).get("value", "")

    org = data.get("organism", {})
    pname = (data.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", ""))
    return ResolvedEntity(
        accession=acc, isoform=isoform, entry_name=data.get("uniProtkbId", ""), protein_name=pname,
        organism=org.get("scientificName", ""), taxon_id=int(org.get("taxonId", 0)),
        reviewed=data.get("entryType", "").startswith("UniProtKB reviewed"), sequence=seq, sp_domain=sp_domain,
        mature_start=mature_start, mature_start_residue=seq[mature_start - 1] if mature_start else None,
        chains=chains, triad_candidates=candidates, triad=triad, triad_ambiguous=ambiguous, asp194=asp194,
        disulfides=disulfides, isoforms=isoforms, retrieved_at=retrieved_at, notes=notes,
    )


def resolve_entity(client: HttpClient, accession: str, isoform: str, extra_isoforms: list[str]) -> ResolvedEntity:
    resp = client.request("GET", UNIPROT_JSON.format(acc=accession))
    ent = parse_entry(resp.json(), isoform, resp.retrieved_at)
    for iso in sorted(set([isoform, *extra_isoforms])):
        if iso.endswith("-1") and iso.split("-")[0] == accession:
            ent.isoform_sequences[iso] = ent.sequence  # canonical sequence is displayed as isoform 1
            continue
        try:
            fasta = client.request("GET", UNIPROT_FASTA.format(acc=iso)).text
            ent.isoform_sequences[iso] = parse_fasta(fasta)
        except HttpError as exc:
            ent.notes.append(f"isoform {iso} sequence unavailable: {exc}")
    return ent


def resolve_target(client: HttpClient, target: Target) -> dict[str, Any]:
    entities = []
    for e in target.entities:
        ent = resolve_entity(client, e.accession, e.isoform, target.exclude_isoforms)
        if ent.organism != e.species:
            raise ValueError(f"{target.id}: UniProt {e.accession} organism {ent.organism!r} != configured {e.species!r}")
        d = ent.to_dict()
        d.update({"role": e.role, "species_exception": e.species_exception, "config_note": e.note})
        entities.append(d)
    return {"id": target.id, "name": target.name, "active_form": target.active_form,
            "entity_decision": target.entity_decision, "exclude_isoforms": target.exclude_isoforms,
            "manual_review_flags": target.manual_review_flags, "entities": entities}


def resolve_all(settings: Settings, client: HttpClient, target_ids: list[str] | None = None) -> dict[str, Any]:
    out = {}
    for t in settings.targets.targets:
        if target_ids and t.id not in target_ids:
            continue
        log.info("UniProt: resolving %s (%s)", t.id, ", ".join(t.accessions))
        out[t.id] = resolve_target(client, t)
    return out
