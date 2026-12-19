"""Configuration loading and validation.

All scientific parameters come from YAML files in the config directory. Each file is
validated against a pydantic model so that typos fail loudly instead of silently
falling back to defaults.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, model_validator

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_DIR = PROJECT_ROOT / "config"


class ConfigError(ValueError):
    """Raised when a configuration file is missing or invalid."""


class _Strict(BaseModel):
    model_config = ConfigDict(extra="forbid")


# --------------------------------------------------------------------------- targets


class Entity(_Strict):
    accession: str
    isoform: str
    species: str
    role: Literal["primary", "alternative"] = "primary"
    species_exception: bool = False
    note: str | None = None


class Target(_Strict):
    id: str
    name: str
    active_form: str
    entities: list[Entity]
    exclude_isoforms: list[str] = Field(default_factory=list)
    allowed_ligand_classes: list[str] | None = None
    entity_decision: Literal["fixed", "pending_review"] = "fixed"
    manual_review_flags: list[str] = Field(default_factory=list)
    # Ile16–Asp194 salt-bridge evidence for activation; disabled where the protease domain has no
    # free Ile16-type N-terminus (complement factor B / Bb, decision D11).
    activation_salt_bridge_check: bool = True

    @property
    def accessions(self) -> list[str]:
        return [e.accession for e in self.entities]

    @model_validator(mode="after")
    def _one_primary(self) -> "Target":
        n_primary = sum(e.role == "primary" for e in self.entities)
        if n_primary != 1:
            raise ValueError(f"target {self.id}: exactly one primary entity required, got {n_primary}")
        return self


class TargetsConfig(_Strict):
    reference_target: str
    targets: list[Target]

    @model_validator(mode="after")
    def _check(self) -> "TargetsConfig":
        ids = [t.id for t in self.targets]
        if len(set(ids)) != len(ids):
            raise ValueError("duplicate target ids")
        if self.reference_target not in ids:
            raise ValueError(f"reference target {self.reference_target} not among targets")
        return self

    def get(self, target_id: str) -> Target:
        for t in self.targets:
            if t.id == target_id:
                return t
        raise ConfigError(f"unknown target id {target_id!r}; known: {[t.id for t in self.targets]}")


# --------------------------------------------------------------------------- environment


class SchrodingerConfig(_Strict):
    env_var: str = "SCHRODINGER"
    search_globs: list[str]
    preferred_release: str | None = None
    required_env: dict[str, str] = Field(default_factory=dict)
    licence_features: list[str] = Field(default_factory=list)
    python_modules: list[str] = Field(default_factory=list)
    utilities: list[str] = Field(default_factory=list)
    timeout_s: int = 300


class EnvironmentConfig(_Strict):
    schrodinger: SchrodingerConfig
    external_tools: dict[str, list[str]]
    network_endpoints: dict[str, str]


# --------------------------------------------------------------------------- selection

# The selection config is large and mostly nested numeric settings; it is validated by
# its own model in structure_selection.py / selection_config.py when that phase runs.


# --------------------------------------------------------------------------- loading


def read_yaml(path: Path) -> Any:
    if not path.is_file():
        raise ConfigError(f"configuration file not found: {path}")
    try:
        return yaml.safe_load(path.read_text())
    except yaml.YAMLError as exc:
        raise ConfigError(f"invalid YAML in {path}: {exc}") from exc


def file_hash(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def object_hash(obj: Any) -> str:
    """Stable hash of a JSON-serialisable object (used for config provenance)."""
    blob = json.dumps(obj, sort_keys=True, default=str, separators=(",", ":")).encode()
    return hashlib.sha256(blob).hexdigest()


class Settings:
    """Lazy access to all config files of one config directory."""

    def __init__(self, config_dir: Path | None = None):
        self.config_dir = Path(config_dir or DEFAULT_CONFIG_DIR).resolve()
        self.project_root = self.config_dir.parent
        self._cache: dict[str, Any] = {}

    def path(self, name: str) -> Path:
        return self.config_dir / name

    def raw(self, name: str) -> Any:
        if name not in self._cache:
            self._cache[name] = read_yaml(self.path(name))
        return self._cache[name]

    def _model(self, name: str, model: type[BaseModel]) -> Any:
        key = f"model:{name}"
        if key not in self._cache:
            try:
                self._cache[key] = model.model_validate(self.raw(name))
            except ValueError as exc:
                raise ConfigError(f"{self.path(name)}: {exc}") from exc
        return self._cache[key]

    @property
    def targets(self) -> TargetsConfig:
        return self._model("targets.yaml", TargetsConfig)

    @property
    def reference_target(self) -> str:
        """The reference protease, defined once in targets.yaml (step 1)."""
        return self.targets.reference_target

    def check_reference(self, target: str, source: str) -> str:
        """Fail loudly when a later step is configured for another reference than targets.yaml declares."""
        if target != self.reference_target:
            raise ConfigError(f"{source} uses reference target {target!r}, but config/targets.yaml declares "
                              f"reference_target: {self.reference_target!r}. Keep them identical.")
        return target

    @property
    def environment(self) -> EnvironmentConfig:
        return self._model("environment.yaml", EnvironmentConfig)

    @property
    def selection(self):
        from .selection_config import SelectionConfig

        return self._model("selection.yaml", SelectionConfig)

    def curation(self, name: str) -> Any:
        path = self.config_dir / "curation" / name
        if not path.is_file():
            return None
        return read_yaml(path)

    def hash_of(self, *names: str) -> str:
        return object_hash({n: file_hash(self.path(n)) for n in names})

    # data locations (relative to the project root, never hard-coded in algorithms)
    @property
    def data_dir(self) -> Path:
        return self.project_root / "data"

    @property
    def reports_dir(self) -> Path:
        return self.project_root / "reports"
