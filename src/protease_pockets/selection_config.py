"""Validation model for config/selection.yaml."""

from __future__ import annotations

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid")


Anchors = list[tuple[float, float]]


def _check_anchors(v: Anchors) -> Anchors:
    xs = [x for x, _ in v]
    if len(v) < 2 or xs != sorted(xs):
        raise ValueError("anchors need >= 2 points sorted by x")
    return v


class Search(_Strict):
    experimental_methods: list[str]
    graphql_batch_size: int = 50


class Tiers(_Strict):
    tier_b_top_k: int
    tier_b_top_k_polypeptide: int
    always_include_drug_status: list[str]
    always_include_direct_affinity: bool


class Fragment(_Strict):
    max_heavy_atoms: int
    keywords: list[str]


class Ligands(_Strict):
    additives: list[str]
    amino_acid_components: list[str]
    active_site_distance_A: float
    polypeptide_active_site_distance_A: float
    covalent_fallback_distance_A: float
    fragment: Fragment
    ligand_class_factors: dict[str, float]

    @field_validator("additives", "amino_acid_components")
    @classmethod
    def _upper(cls, v: list[str]) -> list[str]:
        return sorted({x.upper() for x in v})


class Triad(_Strict):
    his_ne2_ser_og_max_A: float
    his_nd1_asp_od_max_A: float


class Activation(_Strict):
    salt_bridge_max_A: float
    peptide_bond_max_A: float


class Eligibility(_Strict):
    max_resolution_xray_A: float
    preferred_resolution_A: float
    max_resolution_em_A: float
    min_em_ligand_q_score: float
    min_sp_domain_identity: float
    min_sp_domain_coverage: float
    triad: Triad
    activation: Activation
    pocket_radius_A: float


class PocketScoring(_Strict):
    weights: dict[str, float]
    rfree_anchors: Anchors
    clashscore_anchors: Anchors

    @field_validator("rfree_anchors", "clashscore_anchors")
    @classmethod
    def _anchors(cls, v: Anchors) -> Anchors:
        return _check_anchors(v)


class LigandScoring(_Strict):
    weights: dict[str, float]
    rscc_anchors: Anchors
    occupancy_anchors: Anchors

    @field_validator("rscc_anchors", "occupancy_anchors")
    @classmethod
    def _anchors(cls, v: Anchors) -> Anchors:
        return _check_anchors(v)


class AffinityScoring(_Strict):
    direct_ki_kd: float
    direct_ic50: float
    direct_kinetic: float
    qualified: float
    uncertain: float
    analogue: float
    missing: float


class Scoring(_Strict):
    weights: dict[str, float]
    pocket: PocketScoring
    ligand: LigandScoring
    affinity: AffinityScoring
    drug: dict[str, float]
    resolution_anchors: Anchors

    @field_validator("resolution_anchors")
    @classmethod
    def _anchors(cls, v: Anchors) -> Anchors:
        return _check_anchors(v)

    @model_validator(mode="after")
    def _weights(self) -> "Scoring":
        expected = {"pocket", "ligand", "affinity", "drug", "resolution"}
        if set(self.weights) != expected:
            raise ValueError(f"scoring.weights must have exactly {sorted(expected)}")
        for name, w in (("scoring.weights", self.weights), ("scoring.pocket.weights", self.pocket.weights),
                        ("scoring.ligand.weights", self.ligand.weights)):
            if abs(sum(w.values()) - 1.0) > 1e-6:
                raise ValueError(f"{name} must sum to 1 (got {sum(w.values())})")
        return self


class Robustness(_Strict):
    one_at_a_time_factors: list[float]
    dirichlet_samples: int
    dirichlet_concentration: float
    seed: int
    unstable_top1_fraction: float


class Shortlist(_Strict):
    keep: int = Field(ge=1)
    min_keep: int = Field(ge=1)


class SelectionConfig(_Strict):
    endpoints: dict[str, str]
    search: Search
    tiers: Tiers
    ligands: Ligands
    eligibility: Eligibility
    scoring: Scoring
    robustness: Robustness
    shortlist: Shortlist
