"""Step-manifest resume behaviour of the pipeline (no network)."""

import yaml

from protease_pockets.config import Settings
from protease_pockets.pipeline import Pipeline
from protease_pockets.provenance import write_json


def _project(tmp_path):
    (tmp_path / "config" / "curation").mkdir(parents=True)
    src = Settings().config_dir
    (tmp_path / "config" / "selection.yaml").write_text((src / "selection.yaml").read_text())
    (tmp_path / "config" / "targets.yaml").write_text(yaml.safe_dump({"reference_target": "TGT", "targets": [
        {"id": "TGT", "name": "T", "active_form": "a",
         "entities": [{"accession": "P1", "isoform": "P1-1", "species": "Homo sapiens", "role": "primary"}]}]}))
    return Pipeline(Settings(tmp_path / "config"), offline=True)


def test_step_is_skipped_until_inputs_or_code_change(tmp_path):
    p = _project(tmp_path)
    calls = []
    out = p.meta_dir / "demo.json"

    def work():
        calls.append(1)
        write_json(out, {"n": len(calls)})
        return [out]

    for _ in range(2):
        p._run_step("demo", "TGT", {}, ["targets.yaml"], work)
    assert len(calls) == 1  # second run skipped

    p.force = True
    p._run_step("demo", "TGT", {}, ["targets.yaml"], work)
    assert len(calls) == 2  # --force re-runs

    p.force = False
    cfg = p.s.config_dir / "targets.yaml"
    cfg.write_text(cfg.read_text() + "\n# touched\n")
    p.s._cache.clear()
    p._run_step("demo", "TGT", {}, ["targets.yaml"], work)
    assert len(calls) == 3  # config change invalidates

    out.write_text('{"tampered": true}')
    p._run_step("demo", "TGT", {}, ["targets.yaml"], work)
    assert len(calls) == 4  # modified output invalidates


def test_unknown_target_rejected(tmp_path):
    p = _project(tmp_path)
    assert p.target_ids(None) == ["TGT"]
    try:
        p.target_ids(["NOPE"])
    except ValueError as exc:
        assert "NOPE" in str(exc)
    else:
        raise AssertionError("unknown target accepted")
