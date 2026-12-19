"""Bridge between the standard Python environment and Schrödinger's Python.

Schrödinger modules are never imported here. Code that needs them lives in
``protease_pockets.schrodinger`` and is executed as a subprocess:

    $SCHRODINGER/run python3 -m protease_pockets.schrodinger.<module> --input in.json --output out.json

with ``PYTHONPATH=<project>/src`` and the required environment variables from
``config/environment.yaml`` (e.g. ``GLIBC_TUNABLES`` on Ubuntu 26.04). The installation itself is
never modified.
"""

from __future__ import annotations

import glob
import json
import logging
import os
import re
import shlex
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .config import PROJECT_ROOT, SchrodingerConfig

log = logging.getLogger(__name__)


class SchrodingerUnavailable(RuntimeError):
    """No usable Schrödinger installation was found."""


class SchrodingerJobError(RuntimeError):
    """A Schrödinger subprocess failed."""


@dataclass
class Installation:
    root: Path
    release: str | None
    build: str | None
    source: str  # "env" or "glob"

    @property
    def run(self) -> Path:
        return self.root / "run"

    def utility(self, name: str) -> Path:
        for candidate in (self.root / "utilities" / name, self.root / name):
            if candidate.exists():
                return candidate
        raise SchrodingerUnavailable(f"utility {name!r} not found under {self.root}")


_VERSION_RE = re.compile(r"Schrodinger Suite (\S+), Build (\S+)")


def _read_release(root: Path) -> tuple[str | None, str | None]:
    vfile = root / "version.txt"
    if not vfile.is_file():
        return None, None
    m = _VERSION_RE.search(vfile.read_text())
    return (m.group(1), m.group(2)) if m else (None, None)


def find_installations(cfg: SchrodingerConfig) -> list[Installation]:
    """All Schrödinger installations: $SCHRODINGER first, then config search globs."""
    found: list[Installation] = []
    seen: set[Path] = set()

    def _add(path: Path, source: str) -> None:
        path = path.resolve()
        if path in seen or not (path / "run").is_file():
            return
        seen.add(path)
        release, build = _read_release(path)
        found.append(Installation(path, release, build, source))

    env = os.environ.get(cfg.env_var)
    if env:
        _add(Path(env), "env")
    for pattern in cfg.search_globs:
        for p in sorted(glob.glob(pattern)):
            _add(Path(p), "glob")
    return found


def select_installation(cfg: SchrodingerConfig) -> Installation:
    installs = find_installations(cfg)
    if not installs:
        raise SchrodingerUnavailable(
            f"no Schrödinger installation found (${cfg.env_var} unset or invalid; globs {cfg.search_globs})"
        )
    for inst in installs:
        if inst.source == "env":
            return inst
    for inst in installs:
        if cfg.preferred_release and inst.release == cfg.preferred_release:
            return inst
    return installs[0]


@dataclass
class Bridge:
    cfg: SchrodingerConfig
    installation: Installation | None = None
    dry_run: bool = False
    project_root: Path = PROJECT_ROOT
    commands: list[str] = field(default_factory=list)  # record of executed/planned commands

    def __post_init__(self) -> None:
        if self.installation is None:
            self.installation = select_installation(self.cfg)

    # ------------------------------------------------------------------ environment
    def env(self, with_required: bool = True) -> dict[str, str]:
        env = dict(os.environ)
        env[self.cfg.env_var] = str(self.installation.root)
        src = str(self.project_root / "src")
        env["PYTHONPATH"] = src + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
        if with_required:
            env.update(self.cfg.required_env)
        else:
            for key in self.cfg.required_env:
                env.pop(key, None)
        return env

    def _execute(self, cmd: list[str], with_required: bool = True, timeout: int | None = None,
                 cwd: Path | None = None) -> subprocess.CompletedProcess:
        prefix = " ".join(f"{k}={v}" for k, v in self.cfg.required_env.items()) if with_required else ""
        printable = (prefix + " " if prefix else "") + " ".join(shlex.quote(c) for c in cmd)
        self.commands.append(printable)
        if self.dry_run:
            log.info("[dry-run] %s", printable)
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        log.debug("exec %s", printable)
        return subprocess.run(
            cmd, env=self.env(with_required), capture_output=True, text=True,
            timeout=timeout or self.cfg.timeout_s, cwd=cwd,
        )

    # ------------------------------------------------------------------ public
    def run_python(self, code: str, with_required: bool = True, timeout: int | None = None):
        return self._execute([str(self.installation.run), "python3", "-c", code], with_required, timeout)

    def run_utility(self, name: str, args: list[str], timeout: int | None = None, cwd: Path | None = None):
        return self._execute([str(self.installation.utility(name)), *args], True, timeout, cwd)

    def run_module(self, module: str, payload: dict[str, Any], timeout: int | None = None) -> dict[str, Any]:
        """Run ``protease_pockets.schrodinger.<module>`` with a JSON payload; return its JSON result."""
        with tempfile.TemporaryDirectory(prefix="pp_schrod_") as tmp:
            inp = Path(tmp) / "input.json"
            out = Path(tmp) / "output.json"
            payload = {**payload, "workdir": tmp}
            inp.write_text(json.dumps(payload))
            cmd = [str(self.installation.run), "python3", "-m", f"protease_pockets.schrodinger.{module}",
                   "--input", str(inp), "--output", str(out)]
            proc = self._execute(cmd, True, timeout, cwd=Path(tmp))
            if self.dry_run:
                return {"dry_run": True, "command": self.commands[-1]}
            if proc.returncode != 0 or not out.is_file():
                raise SchrodingerJobError(
                    f"{module} failed (exit {proc.returncode}):\n{proc.stderr[-3000:]}\n{proc.stdout[-1000:]}"
                )
            result = json.loads(out.read_text())
            result.setdefault("stderr_tail", proc.stderr[-2000:])
            return result
