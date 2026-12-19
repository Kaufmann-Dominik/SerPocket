"""Provenance: checksums, run logs, step manifests and resume logic."""

from __future__ import annotations

import datetime as _dt
import hashlib
import json
import logging
import platform
import subprocess
import sys
from dataclasses import dataclass, field
from importlib import metadata
from pathlib import Path
from typing import Any, Iterable

from . import __version__

log = logging.getLogger(__name__)

TRACKED_PACKAGES = ("numpy", "pandas", "gemmi", "rdkit", "biopython", "requests", "pydantic", "pyyaml", "scipy")


def utc_now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).replace(microsecond=0).isoformat()


def sha256_file(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def git_commit(repo: Path) -> dict[str, Any]:
    def _git(*args: str) -> str | None:
        try:
            out = subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True, timeout=10)
        except (OSError, subprocess.TimeoutExpired):
            return None
        return out.stdout.strip() if out.returncode == 0 else None

    # Only modified TRACKED files make the tree dirty: untracked files are typically the outputs of the run itself.
    status = _git("status", "--porcelain", "--untracked-files=no")
    return {"commit": _git("rev-parse", "HEAD"), "dirty": bool(status) if status is not None else None}


def package_versions(packages: Iterable[str] = TRACKED_PACKAGES) -> dict[str, str | None]:
    out: dict[str, str | None] = {}
    for name in packages:
        try:
            out[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            out[name] = None
    return out


def code_hash(package_dir: Path | None = None) -> str:
    """SHA256 over the package sources (``*.py``), so code changes invalidate step manifests."""
    root = package_dir or Path(__file__).resolve().parent
    h = hashlib.sha256()
    for p in sorted(root.rglob("*")):
        if p.is_file() and p.suffix in (".py", ".j2") and "__pycache__" not in p.parts:
            h.update(str(p.relative_to(root)).encode())
            h.update(p.read_bytes())
    return h.hexdigest()


def runtime_info(project_root: Path) -> dict[str, Any]:
    return {
        "protease_pockets": __version__,
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "git": git_commit(project_root),
        "packages": package_versions(),
    }


def setup_logging(log_dir: Path, command: str, level: str = "INFO") -> Path:
    """Log to console and to logs/{timestamp}_{command}.log."""
    log_dir.mkdir(parents=True, exist_ok=True)
    stamp = _dt.datetime.now().strftime("%Y%m%dT%H%M%S")
    path = log_dir / f"{stamp}_{command}.log"
    root = logging.getLogger()
    root.handlers.clear()
    root.setLevel(level.upper())
    fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(name)s: %(message)s")
    fh = logging.FileHandler(path)
    fh.setFormatter(fmt)
    sh = logging.StreamHandler()
    sh.setFormatter(logging.Formatter("%(levelname)-7s %(message)s"))
    root.addHandler(fh)
    root.addHandler(sh)
    return path


# --------------------------------------------------------------------------- step manifests


@dataclass
class StepManifest:
    """Record of one pipeline step: what went in, what came out, with which code/config."""

    step: str
    key: str  # e.g. target id or "all"
    inputs: dict[str, str] = field(default_factory=dict)  # name -> sha256
    config_hash: str = ""
    code_version: str = __version__
    code_hash: str = field(default_factory=lambda: code_hash())
    outputs: dict[str, str] = field(default_factory=dict)  # relative path -> sha256
    started: str = field(default_factory=utc_now)
    finished: str | None = None
    runtime: dict[str, Any] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)

    def fingerprint(self) -> str:
        blob = json.dumps(
            {"inputs": self.inputs, "config": self.config_hash, "code": self.code_version, "code_hash": self.code_hash},
            sort_keys=True
        ).encode()
        return sha256_bytes(blob)


class StepStore:
    """Stores step manifests under data/metadata/steps/ and decides whether a step can be skipped."""

    def __init__(self, project_root: Path):
        self.project_root = project_root
        self.dir = project_root / "data" / "metadata" / "steps"

    def _path(self, step: str, key: str) -> Path:
        return self.dir / f"{step}__{key}.json"

    def load(self, step: str, key: str) -> StepManifest | None:
        path = self._path(step, key)
        if not path.is_file():
            return None
        data = json.loads(path.read_text())
        data.setdefault("code_hash", "")  # manifests written before code hashing never count as current
        known = set(StepManifest.__dataclass_fields__)
        return StepManifest(**{k: v for k, v in data.items() if k in known})

    def is_current(self, manifest: StepManifest) -> bool:
        """True when a previous run had identical inputs/config/code and its outputs are unchanged."""
        prev = self.load(manifest.step, manifest.key)
        if prev is None or prev.finished is None or prev.fingerprint() != manifest.fingerprint():
            return False
        for rel, digest in prev.outputs.items():
            path = self.project_root / rel
            if not path.is_file() or sha256_file(path) != digest:
                return False
        return True

    def save(self, manifest: StepManifest, output_paths: Iterable[Path]) -> Path:
        manifest.outputs = {
            str(p.resolve().relative_to(self.project_root)): sha256_file(p) for p in sorted(output_paths) if p.is_file()
        }
        manifest.finished = utc_now()
        manifest.runtime = runtime_info(self.project_root)
        self.dir.mkdir(parents=True, exist_ok=True)
        path = self._path(manifest.step, manifest.key)
        path.write_text(json.dumps(manifest.__dict__, indent=2, sort_keys=True) + "\n")
        return path


def write_json(path: Path, obj: Any) -> Path:
    """Deterministic JSON writer (sorted keys, trailing newline)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, default=str, ensure_ascii=False) + "\n")
    return path


def read_json(path: Path) -> Any:
    return json.loads(path.read_text())
