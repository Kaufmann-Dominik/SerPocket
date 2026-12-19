"""Milestone 1 gate: data/selected/ is only populated after human approval."""

import json

import pytest
import yaml

from protease_pockets.config import Settings
from protease_pockets.pipeline import Pipeline
from protease_pockets.provenance import write_json

from .selection_helpers import annotation, candidate, evidence, resolved, target


@pytest.fixture
def project(tmp_path):
    """Minimal project tree with one target, one analysed entry and its raw file."""
    (tmp_path / "config" / "curation").mkdir(parents=True)
    src = Settings().config_dir
    for name in ("selection.yaml",):
        (tmp_path / "config" / name).write_text((src / name).read_text())
    targets = {"reference_target": "TGT", "targets": [
        {"id": "TGT", "name": "Test protease", "active_form": "active",
         "entities": [{"accession": "P1", "isoform": "P1-1", "species": "Homo sapiens", "role": "primary"}]}]}
    (tmp_path / "config" / "targets.yaml").write_text(yaml.safe_dump(targets))
    s = Settings(tmp_path / "config")
    p = Pipeline(s, offline=True)
    from protease_pockets.structure_selection import select_target

    ann = annotation("1AAA")
    cand = candidate("1AAA")
    sel = select_target(target(), resolved(), [cand], [{"pdb_id": "1AAA", "accession": "P1", "passes": True}],
                        [ann], evidence({"1AAA": ("direct_ki_kd", "approved")}), s.selection, [])
    write_json(p.selection_file("TGT"), sel)
    raw = p.raw_dir("TGT")
    raw.mkdir(parents=True)
    (raw / "1AAA.cif").write_text("data_1AAA\n")
    from protease_pockets.provenance import sha256_file

    (raw / "1AAA.cif.meta.json").write_text(json.dumps({"sha256": sha256_file(raw / "1AAA.cif")}))
    return s, p


def _review(s, **kw):
    data = {"reviews": {"TGT": {"status": "pending", "approved_pdb_id": None, "reviewer": None, "date": None, **kw}}}
    (s.config_dir / "curation" / "selection_review.yaml").write_text(yaml.safe_dump(data))


def test_refuses_without_review_file(project):
    s, p = project
    ok, problems, out = p.validate_selection()
    assert not ok and "missing" in problems[0] and out is None


def test_refuses_while_pending(project):
    s, p = project
    _review(s)
    ok, problems, _ = p.validate_selection()
    assert not ok and "pending" in problems[0]
    assert not (s.data_dir / "selected").exists()


def test_refuses_without_reviewer_or_date(project):
    s, p = project
    _review(s, status="approved", approved_pdb_id="1AAA")
    ok, problems, _ = p.validate_selection()
    assert not ok and "reviewer" in problems[0]


def test_refuses_entry_not_analysed(project):
    s, p = project
    _review(s, status="approved", approved_pdb_id="9ZZZ", reviewer="DK", date="2026-10-27")
    ok, problems, _ = p.validate_selection()
    assert not ok and "not analysed" in problems[0]


def test_refuses_ineligible_entry(project):
    s, p = project
    sel = json.loads(p.selection_file("TGT").read_text())
    sel["rows"][0].update(eligible=False, reasons=["zymogen / inactive precursor: x"])
    write_json(p.selection_file("TGT"), sel)
    _review(s, status="approved", approved_pdb_id="1AAA", reviewer="DK", date="2026-10-27")
    ok, problems, _ = p.validate_selection()
    assert not ok and "ineligible" in problems[0]


def test_refuses_on_checksum_mismatch(project):
    s, p = project
    (p.raw_dir("TGT") / "1AAA.cif").write_text("tampered\n")
    _review(s, status="approved", approved_pdb_id="1AAA", reviewer="DK", date="2026-10-27")
    ok, problems, _ = p.validate_selection()
    assert not ok and "checksum" in problems[0]


def test_approval_populates_selected(project):
    s, p = project
    _review(s, status="approved", approved_pdb_id="1aaa", reviewer="DK", date="2026-10-27")
    ok, problems, out = p.validate_selection()
    assert ok and not problems
    manifest = yaml.safe_load(out.read_text())["targets"]["TGT"]
    assert manifest["pdb_id"] == "1AAA" and manifest["reviewer"] == "DK"
    assert (s.data_dir / "selected" / "TGT" / "1AAA.cif").is_file()
