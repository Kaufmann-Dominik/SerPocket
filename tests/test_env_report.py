import subprocess

import pytest

from protease_pockets import env_report
from protease_pockets.config import SchrodingerConfig
from protease_pockets.schrodinger_bridge import Bridge, Installation, SchrodingerUnavailable, find_installations, select_installation


def _cfg(globs):
    return SchrodingerConfig(search_globs=globs, required_env={"GLIBC_TUNABLES": "glibc.rtld.execstack=2"})


def test_no_installation(monkeypatch, tmp_path):
    monkeypatch.delenv("SCHRODINGER", raising=False)
    cfg = _cfg([str(tmp_path / "nothing*")])
    assert find_installations(cfg) == []
    with pytest.raises(SchrodingerUnavailable):
        select_installation(cfg)


def _fake_install(tmp_path, name="schrodinger2099-1"):
    root = tmp_path / name
    (root / "utilities").mkdir(parents=True)
    (root / "run").write_text("#!/bin/sh\n")
    (root / "version.txt").write_text("Schrodinger Suite 2099-1, Build 7\n")
    return root


def test_installation_from_glob(monkeypatch, tmp_path):
    monkeypatch.delenv("SCHRODINGER", raising=False)
    root = _fake_install(tmp_path)
    inst = select_installation(_cfg([str(tmp_path / "schrodinger*")]))
    assert inst.root == root.resolve() and inst.release == "2099-1" and inst.build == "7"


def test_tunable_detection(monkeypatch, tmp_path):
    root = _fake_install(tmp_path)
    bridge = Bridge(_cfg([]), installation=Installation(root, "2099-1", "7", "glob"))

    def fake_run(cmd, env, **kw):
        ok = env.get("GLIBC_TUNABLES") == "glibc.rtld.execstack=2"
        return subprocess.CompletedProcess(cmd, 0 if ok else 1, stdout="ok\n" if ok else "",
                                           stderr="" if ok else "ImportError: libxtb.so.6: cannot enable executable stack")

    monkeypatch.setattr(subprocess, "run", fake_run)
    result = env_report._tunable_test(bridge)
    assert result["required"] is True
    assert "libxtb" in result["without_required_env"]["error"]


def test_bridge_env_and_dry_run(tmp_path):
    root = _fake_install(tmp_path)
    bridge = Bridge(_cfg([]), installation=Installation(root, "2099-1", "7", "glob"), dry_run=True)
    env = bridge.env()
    assert env["GLIBC_TUNABLES"] == "glibc.rtld.execstack=2"
    assert env["PYTHONPATH"].split(":")[0].endswith("src")
    res = bridge.run_module("env_probe", {"x": 1})
    assert res["dry_run"] and "protease_pockets.schrodinger.env_probe" in res["command"]
    assert "GLIBC_TUNABLES=glibc.rtld.execstack=2" in res["command"]


def test_missing_dependencies_lists_failures():
    report = {
        "schrodinger": {"selected": {"root": "/x"}, "utilities": {"prepwizard": None},
                        "licences": {"BIOLUMINATE_MAIN": {"available": False}},
                        "probe": {"imports": {"schrodinger.foo": {"ok": False}}, "round_trip": {"ok": False}}},
        "tools": {"executables": {"probis": None, "mkdssp": "/usr/bin/mkdssp"}},
        "network": {"rcsb": {"ok": True}},
    }
    missing = env_report.missing_dependencies(report)
    assert "Schrödinger utility prepwizard" in missing
    assert "Schrödinger licence feature BIOLUMINATE_MAIN" in missing
    assert "executable probis" in missing
    assert "faithful mmCIF/MAE/MAEGZ round trip" in missing
    assert not any("mkdssp" in m for m in missing)
