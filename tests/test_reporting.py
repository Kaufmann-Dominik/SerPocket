import re

from protease_pockets.reporting import SECTION_TITLES, render_report, write_outputs
from protease_pockets.structure_selection import select_target

from .selection_helpers import annotation, candidate, evidence, resolved, target


def _sel(settings, n_targets=10):
    sels, cands, pre, evs = [], {}, {}, {}
    for i in range(n_targets):
        t = target()
        t = t.model_copy(update={"id": f"T{i}", "name": f"Protease {i}"})
        pdbs = [f"{i}AA{k}" for k in range(3)]
        anns = [annotation(p) for p in pdbs]
        cs = [candidate(p, res=1.5 + 0.2 * k) for k, p in enumerate(pdbs)]
        ev = evidence({pdbs[0]: ("direct_ki_kd", "approved")})
        pr = [{"pdb_id": p, "accession": "P1", "passes": True, "reasons": []} for p in pdbs]
        sels.append(select_target(t, resolved(), cs, pr, anns, ev, settings.selection, []))
        cands[t.id], pre[t.id], evs[t.id] = cs, pr, ev
    return sels, cands, pre, evs


def test_report_has_ten_sections_with_ten_items(settings):
    sels, _, _, evs = _sel(settings)
    md = render_report(sels, evs, dict(settings.selection.scoring.weights), {"report_basis": "2026-10-27"})
    for i in range(10):
        assert f"## {i + 1}. Protease {i} (T{i})" in md
    for title in SECTION_TITLES:
        assert md.count(f". {title}") == 10
    assert "## Final comparison of the ten proteases" in md
    final = md.split("## Final comparison of the ten proteases")[1].split("##")[0]
    assert len([l for l in final.splitlines() if re.match(r"^\| \d+ \|", l)]) == 10


def test_links_well_formed(settings):
    sels, _, _, evs = _sel(settings, 1)
    md = render_report(sels, evs, dict(settings.selection.scoring.weights), {"report_basis": "x"})
    assert "[0AA0](https://www.rcsb.org/structure/0AA0)" in md
    assert "(https://doi.org/10.1/x)" in md and "(https://pubmed.ncbi.nlm.nih.gov/1/)" in md


def test_missing_affinity_reported_explicitly(settings):
    sels, _, _, evs = _sel(settings, 1)
    evs["T0"]["ligands"].clear()
    md = render_report(sels, evs, dict(settings.selection.scoring.weights), {"report_basis": "x"})
    assert "**Missing:** no experimental Ki/Kd/IC50" in md


def test_write_outputs_files_and_determinism(settings, tmp_path):
    sels, cands, pre, evs = _sel(settings, 2)
    w = dict(settings.selection.scoring.weights)
    paths = write_outputs(tmp_path, sels, cands, pre, evs, w, {"report_basis": "2026-10-27"})
    names = sorted(p.name for p in paths)
    assert names == sorted(["candidate_structures.csv", "ranking_details.csv", "ligand_affinities.csv",
                            "drug_classification.csv", "selected_structures.yaml", "structure_selection_report.md"])
    first = {p.name: p.read_bytes() for p in paths}
    paths = write_outputs(tmp_path, sels, cands, pre, evs, w, {"report_basis": "2026-10-27"})
    assert first == {p.name: p.read_bytes() for p in paths}
    assert "review_status: pending" in (tmp_path / "selected_structures.yaml").read_text()


def test_systematic_flag_reported(settings):
    """A flag shared by nearly all eligible candidates is called out as a property of the target."""
    from protease_pockets.reporting import _systematic_flags

    rows = [{"eligible": True, "flags": ["triad geometry outside limits"]} for _ in range(5)]
    rows.append({"eligible": True, "flags": []})
    (text, n, tot), = _systematic_flags(rows)
    assert text == "triad geometry outside limits" and (n, tot) == (5, 6)
    assert _systematic_flags(rows[:2]) == []  # too few candidates to call it systematic
