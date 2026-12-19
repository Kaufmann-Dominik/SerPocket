"""Phase 0: environment detection report.

Everything is detected at runtime; nothing is assumed from the reconnaissance. The report lists
missing dependencies explicitly and never modifies the Schrödinger installation.
"""

from __future__ import annotations

import json
import logging
import os
import platform
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import requests

from .config import Settings
from .provenance import git_commit, package_versions, utc_now, write_json
from .schrodinger_bridge import Bridge, SchrodingerJobError, SchrodingerUnavailable, find_installations

log = logging.getLogger(__name__)

FIXTURE = "tests/fixtures/thrombin_1ppb_site.cif"


def _os_release() -> str:
    try:
        for line in Path("/etc/os-release").read_text().splitlines():
            if line.startswith("PRETTY_NAME="):
                return line.split("=", 1)[1].strip('"')
    except OSError:
        pass
    return platform.platform()


def system_info(project_root: Path) -> dict[str, Any]:
    libc = platform.libc_ver()
    return {
        "os": _os_release(),
        "kernel": platform.release(),
        "machine": platform.machine(),
        "glibc": f"{libc[0]} {libc[1]}".strip(),
        "python": sys.version.split()[0],
        "python_executable": sys.executable,
        "conda_env": Path(sys.prefix).name if (Path(sys.prefix) / "conda-meta").is_dir() else None,
        "project_git": git_commit(project_root),
        "packages": package_versions(),
    }


# --------------------------------------------------------------------------- Schrödinger


def _tunable_test(bridge: Bridge) -> dict[str, Any]:
    code = "import schrodinger.structure; print('ok')"
    result = {}
    for label, with_req in (("without_required_env", False), ("with_required_env", True)):
        proc = bridge.run_python(code, with_required=with_req, timeout=120)
        err = (proc.stderr or "").strip().splitlines()
        result[label] = {"ok": proc.returncode == 0 and "ok" in proc.stdout, "error": err[-1] if err else None}
    result["required_env"] = bridge.cfg.required_env
    result["required"] = (not result["without_required_env"]["ok"]) and result["with_required_env"]["ok"]
    return result


def _licence_features(bridge: Bridge) -> dict[str, dict[str, Any]]:
    out = {}
    for feature in bridge.cfg.licence_features:
        try:
            proc = bridge.run_utility("lictest", ["-t", feature], timeout=90)
        except (SchrodingerUnavailable, subprocess.TimeoutExpired) as exc:
            out[feature] = {"available": None, "detail": str(exc)}
            continue
        text = (proc.stdout + proc.stderr).strip()
        out[feature] = {"available": proc.returncode == 0, "detail": text.splitlines()[-1] if text else ""}
    return out


def _prepwizard_cli(bridge: Bridge) -> dict[str, Any]:
    proc = bridge.run_utility("prepwizard", ["-h"], timeout=120)
    text = proc.stdout + proc.stderr
    ff = re.search(r"-f \{([^}]*)\}", text)
    ff_default = re.search(r"Options: [^\n]*\(default ([^)]+)\)", text)
    flags = sorted(set(re.findall(r"^\s+(-[A-Za-z_][\w]*)", text, flags=re.M)))
    return {
        "available": proc.returncode == 0,
        "force_field_choices": ff.group(1).split(",") if ff else None,
        "force_field_default": ff_default.group(1) if ff_default else None,
        "n_flags": len(flags),
        "flags": flags,
    }


def schrodinger_info(settings: Settings, run_probe: bool = True) -> dict[str, Any]:
    cfg = settings.environment.schrodinger
    info: dict[str, Any] = {
        "env_var": cfg.env_var,
        "env_value": os.environ.get(cfg.env_var),
        "installations": [
            {"root": str(i.root), "release": i.release, "build": i.build, "source": i.source}
            for i in find_installations(cfg)
        ],
    }
    try:
        bridge = Bridge(cfg)
    except SchrodingerUnavailable as exc:
        info["selected"] = None
        info["error"] = str(exc)
        return info
    inst = bridge.installation
    info["selected"] = {"root": str(inst.root), "release": inst.release, "build": inst.build}
    info["run_wrapper"] = str(inst.run)
    info["utilities"] = {}
    for name in cfg.utilities:
        try:
            info["utilities"][name] = str(inst.utility(name))
        except SchrodingerUnavailable:
            info["utilities"][name] = None
    info["tunable_test"] = _tunable_test(bridge)
    if not info["tunable_test"]["with_required_env"]["ok"]:
        info["error"] = "Schrödinger Python does not start even with the configured environment"
        return info
    info["licences"] = _licence_features(bridge)
    info["prepwizard_cli"] = _prepwizard_cli(bridge)
    if run_probe:
        try:
            info["probe"] = bridge.run_module(
                "env_probe",
                {"modules": cfg.python_modules, "fixture": str(settings.project_root / FIXTURE)},
                timeout=cfg.timeout_s,
            )
            info["probe"].pop("stderr_tail", None)
        except SchrodingerJobError as exc:
            info["probe"] = {"error": str(exc)}
    return info


# --------------------------------------------------------------------------- other tools


def tools_info(settings: Settings) -> dict[str, Any]:
    tools = {name: shutil.which(name) for name in settings.environment.external_tools.get("executables", [])}
    return {"executables": tools}


def network_info(settings: Settings, timeout: float = 15.0) -> dict[str, Any]:
    out = {}
    for name, url in settings.environment.network_endpoints.items():
        try:
            if "rcsbsearch" in url:
                resp = requests.post(url, json={"query": {"type": "terminal", "service": "full_text",
                                                          "parameters": {"value": "thrombin"}},
                                                "return_type": "entry", "request_options": {"paginate": {"rows": 1}}},
                                     timeout=timeout)
            elif "graphql" in url:
                resp = requests.post(url, json={"query": "{entry(entry_id:\"1PPB\"){rcsb_id}}"}, timeout=timeout)
            else:
                resp = requests.get(url, timeout=timeout, stream=True)
            out[name] = {"url": url, "status": resp.status_code, "ok": resp.status_code < 400}
        except requests.RequestException as exc:
            out[name] = {"url": url, "status": None, "ok": False, "error": type(exc).__name__}
    return out


# --------------------------------------------------------------------------- report


def missing_dependencies(report: dict[str, Any]) -> list[str]:
    missing = []
    schr = report["schrodinger"]
    if not schr.get("selected"):
        missing.append("Schrödinger installation")
    else:
        for name, path in schr.get("utilities", {}).items():
            if not path:
                missing.append(f"Schrödinger utility {name}")
        for feat, st in schr.get("licences", {}).items():
            if st.get("available") is False:
                missing.append(f"Schrödinger licence feature {feat}")
        for mod, st in (schr.get("probe", {}).get("imports") or {}).items():
            if not st.get("ok"):
                missing.append(f"Schrödinger module {mod}")
        rt = schr.get("probe", {}).get("round_trip", {})
        if rt and not rt.get("ok"):
            missing.append("faithful mmCIF/MAE/MAEGZ round trip")
    for tool, path in report["tools"]["executables"].items():
        if not path:
            missing.append(f"executable {tool}")
    for name, st in report["network"].items():
        if not st.get("ok"):
            missing.append(f"network endpoint {name}")
    return missing


def build_report(settings: Settings, run_probe: bool = True) -> dict[str, Any]:
    report = {
        "generated": utc_now(),
        "system": system_info(settings.project_root),
        "schrodinger": schrodinger_info(settings, run_probe=run_probe),
        "tools": tools_info(settings),
        "network": network_info(settings),
    }
    report["missing"] = missing_dependencies(report)
    return report


def _yes(flag: Any) -> str:
    return {True: "yes", False: "**no**", None: "unknown"}.get(flag, str(flag))


def render_markdown(r: dict[str, Any]) -> str:
    s, sch = r["system"], r["schrodinger"]
    lines = [
        "# Environment report",
        "",
        f"Generated {r['generated']} by `protease-pockets env-report`. All values are detected at runtime.",
        "",
        "## System",
        "",
        "| Item | Value |",
        "|---|---|",
        f"| OS | {s['os']} (kernel {s['kernel']}, {s['machine']}) |",
        f"| glibc | {s['glibc']} |",
        f"| Python (pipeline env) | {s['python']} — `{s['python_executable']}` |",
        f"| Conda env | {s['conda_env']} |",
        f"| Project commit | `{s['project_git'].get('commit')}` (dirty: {s['project_git'].get('dirty')}) |",
        "",
        "Pipeline packages: " + ", ".join(f"{k} {v}" for k, v in s["packages"].items()),
        "",
        "## Schrödinger",
        "",
        f"`${sch['env_var']}` = `{sch.get('env_value')}`",
        "",
        "| Installation | Release | Build | Found via |",
        "|---|---|---|---|",
    ]
    for inst in sch["installations"]:
        lines.append(f"| `{inst['root']}` | {inst['release']} | {inst['build']} | {inst['source']} |")
    if not sch.get("selected"):
        lines += ["", f"**No usable installation:** {sch.get('error')}"]
    else:
        sel = sch["selected"]
        tt = sch["tunable_test"]
        lines += [
            "",
            f"Selected: `{sel['root']}` (release {sel['release']}, build {sel['build']}); wrapper `{sch['run_wrapper']}`.",
            "",
            "### Interpreter start-up",
            "",
            f"- Without `{', '.join(tt['required_env'])}`: {_yes(tt['without_required_env']['ok'])}"
            + (f" — `{tt['without_required_env']['error']}`" if tt["without_required_env"]["error"] else ""),
            f"- With `{', '.join(f'{k}={v}' for k, v in tt['required_env'].items())}`: {_yes(tt['with_required_env']['ok'])}",
            f"- Environment variable required: **{_yes(tt['required'])}**. The bridge injects it into every "
            "Schrödinger subprocess; the installation is not modified.",
        ]
        probe = sch.get("probe", {})
        rel = probe.get("release", {})
        if rel:
            lines += ["", f"Schrödinger Python {rel.get('python')}, release `{rel.get('get_release_name')}`, "
                          f"mmshare {rel.get('get_mmshare_version')}."]
        lines += ["", "### Licence features (`utilities/lictest -t`, existence test only)", "",
                  "| Feature | Available | Detail |", "|---|---|---|"]
        for feat, st in sch.get("licences", {}).items():
            lines.append(f"| {feat} | {_yes(st['available'])} | {st['detail'] or ''} |")
        pw = sch.get("prepwizard_cli", {})
        pp = probe.get("prepwizard", {})
        lines += [
            "", "### Protein Preparation Wizard", "",
            f"- CLI `utilities/prepwizard`: {_yes(pw.get('available'))}; {pw.get('n_flags')} options.",
            f"- Force-field choices: {pw.get('force_field_choices')}; CLI default **{pw.get('force_field_default')}** "
            "→ always pass `-f S-OPLS` (OPLS4) explicitly.",
            f"- Python API `PrepWizardSettings`: {_yes(pp.get('has_PrepWizardSettings'))}; "
            f"`prepare_structure{pp.get('prepare_structure_signature', '')}`: {_yes(pp.get('has_prepare_structure'))}.",
        ]
        defaults = pp.get("settings_defaults") or {}
        keys = ["force_field", "rmsd", "fixheavy", "pH", "epik_pH", "propka_pH", "use_propka", "run_epik",
                "watdist", "delete_far_waters", "sample_water_orientation", "treat_disulfides", "fillsidechains",
                "fillloops", "cap_termini", "max_states"]
        if defaults:
            lines += ["", "Selected `PrepWizardSettings()` defaults:", "", "| Setting | Default |", "|---|---|"]
            lines += [f"| `{k}` | `{defaults.get(k)}` |" for k in keys if k in defaults]
        lines += ["", "### Python modules (imported under `$SCHRODINGER/run`)", "", "| Module | Import |", "|---|---|"]
        for mod, st in (probe.get("imports") or {}).items():
            lines.append(f"| `{mod}` | {'ok' if st.get('ok') else 'FAILED: ' + st.get('error', '')} |")
        rt = probe.get("round_trip", {})
        if rt:
            lines += ["", "### Structure file formats (round trip on the 1PPB thrombin fixture)", "",
                      f"Input: {rt.get('atoms_in')} atoms, {rt.get('residues_in')} residues, insertion codes "
                      "(chymotrypsin numbering) and two covalent links.", "",
                      "| Step | Writer | Atoms | Residues | Numbering + insertion codes kept | Residue names kept |",
                      "|---|---|---|---|---|---|"]
            for st in rt.get("steps", []):
                lines.append(f"| → `{st['format']}` | {st['writer']} | {st['atoms']} | {st['residues']} | "
                             f"{_yes(st['numbering_and_icodes_identical'])} | {_yes(st['residue_names_identical'])} |")
            sw = rt.get("structure_write_cif")
            if sw:
                lines += ["", f"**Caution:** `Structure.write('*.cif')` writes mmCIF: {_yes(sw.get('writes_mmcif'))}. "
                          f"Read back it yields {sw['residues']} residues (names changed: {sw['renamed_residue_names'][:3]}). "
                          "Always write mmCIF with `structure.MMCIFWriter`."]
            if "error" in rt:
                lines.append(f"\nRound trip error: `{rt['error']}`")
        asl = probe.get("asl_icode", {})
        if asl and "error" not in asl:
            lines += ["", "### ASL and insertion codes", "", "| ASL | Residues matched |", "|---|---|"]
            lines += [f"| `{k}` | {v} |" for k, v in asl.items()]
            lines += ["", "`res.num N` alone matches every insertion code; residue selections therefore always add "
                          "`res.inscode` (see `residues.ResidueId.asl`)."]
    t = r["tools"]
    lines += ["", "## Other tools", "", "| Tool | Path |", "|---|---|"]
    lines += [f"| {k} | {v or '**not found**'} |" for k, v in t["executables"].items()]
    lines += ["", "## Network", "", "| Endpoint | Status |", "|---|---|"]
    lines += [f"| {k} | {v.get('status') or v.get('error')} |" for k, v in r["network"].items()]
    lines += ["", "## Missing dependencies", ""]
    lines += [f"- {m}" for m in r["missing"]] or ["- none"]
    return "\n".join(lines) + "\n"


def write_report(settings: Settings, run_probe: bool = True) -> tuple[Path, Path]:
    report = build_report(settings, run_probe=run_probe)
    out_dir = settings.reports_dir / "environment"
    json_path = write_json(out_dir / "environment_report.json", report)
    md_path = out_dir / "environment_report.md"
    md_path.write_text(render_markdown(report))
    return md_path, json_path
