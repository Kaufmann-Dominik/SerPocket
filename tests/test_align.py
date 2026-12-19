"""Phase 5 unit tests: Kabsch, outlier rejection, correspondence, QC (no Schrödinger, no data)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from protease_pockets.align import correspond, qc
from protease_pockets.align.kabsch import apply, iterative_fit, kabsch
from protease_pockets.align.metrics import blosum, pair_metrics
from protease_pockets.align.structures import Protein

CFG = {"fit": {"atoms": ["CA"], "outlier_factor": 2.0, "cycles": 5, "min_pairs": 6, "min_outlier_distance": 1.5},
       "metrics": {"backbone_atoms": ["N", "CA", "C", "O"], "distance_bins": [1.0, 2.0, 3.0]},
       "qc": {"independence_tolerance": 1e-6, "random_seed": 1}}


def _rot(seed: int) -> np.ndarray:
    a, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(3, 3)))
    return a * np.sign(np.linalg.det(a))


def _cloud(n: int = 19, seed: int = 0) -> np.ndarray:
    return np.random.default_rng(seed).normal(scale=6.0, size=(n, 3))


def test_kabsch_recovers_known_transform():
    q = _cloud()
    r, t = _rot(3), np.array([10.0, -4.0, 7.5])
    p = apply(r.T, -r.T @ t, q)                 # p is q moved by the inverse
    rr, tt, rmsd = kabsch(p, q)
    assert rmsd < 1e-10
    assert np.allclose(rr, r) and np.allclose(tt, t)
    assert np.linalg.det(rr) == pytest.approx(1.0)


def test_kabsch_never_returns_a_reflection():
    q = _cloud()
    p = q * np.array([1.0, 1.0, -1.0])          # mirror image: best proper rotation, not the reflection
    rr, _, rmsd = kabsch(p, q)
    assert np.linalg.det(rr) == pytest.approx(1.0)
    assert rmsd > 0.1


def test_outlier_rejection_drops_planted_outlier_and_keeps_rest():
    q = _cloud()
    p = q + np.random.default_rng(5).normal(scale=0.2, size=q.shape)
    p[4] += np.array([6.0, 0.0, 0.0])
    fit = iterative_fit(p, q, 2.0, 5, 6)
    assert 4 in fit["rejected"] and len(fit["kept"]) >= 17
    assert fit["rmsd_fit"] < 0.5


def test_outlier_rejection_respects_min_pairs():
    q = _cloud(8)
    p = q + np.random.default_rng(1).normal(scale=2.0, size=q.shape)
    fit = iterative_fit(p, q, 0.5, 5, 7)        # aggressive factor would drop many
    assert len(fit["kept"]) >= 7
    assert fit["stop_reason"] in ("min_pairs", "converged", "max_cycles")


def test_assignment_is_one_to_one_and_marks_unmapped():
    ref = np.array([[0.0, 0, 0], [3.8, 0, 0], [7.6, 0, 0]])
    cand = np.array([[0.2, 0, 0], [0.5, 0, 0], [7.5, 0, 0]])   # two candidates near ref 0, none near ref 1
    keys = [("A", 1, ""), ("A", 2, ""), ("A", 3, "")]
    rows = correspond.assign(keys, ref, [("B", 10, ""), ("B", 11, ""), ("B", 12, "")], cand, 3.0)
    tgts = [r["target"] for r in rows]
    assert tgts[0] in (("B", 10, ""), ("B", 11, "")) and tgts[2] == ("B", 12, "")
    assert tgts[1] is None or tgts[1] != tgts[0]
    assert len({t for t in tgts if t}) == len([t for t in tgts if t])


def test_assignment_beyond_cutoff_is_unmapped_not_neighbour():
    rows = correspond.assign([("A", 1, "")], np.zeros((1, 3)), [("B", 5, "")], np.array([[4.0, 0, 0]]), 3.0)
    assert rows[0]["target"] is None and rows[0]["nearest"] == ("B", 5, "")


def _protein(name: str, xyz: np.ndarray, chain: str = "B", resname: str = "ALA", r=None, t=None) -> Protein:
    """Residues with a rigid backbone around each C-alpha of ``xyz``, optionally moved by (r, t) as a whole."""
    r = np.eye(3) if r is None else r
    t = np.zeros(3) if t is None else t
    atoms, res = [], {}
    for i, c in enumerate(xyz):
        k = (chain, 100 + i, "")
        bb = {"N": c + [-1.2, 0.5, 0], "CA": c, "C": c + [1.2, 0.5, 0], "O": c + [1.5, 1.6, 0]}
        res[k] = {"resname": resname, "atoms": {n: tuple(r @ v + t) for n, v in bb.items()}}
        atoms += [{"role": "protein"}]
    return Protein(name, "XXXX", None, {"sp_domain": [100, 100 + len(xyz)]}, atoms, res)  # type: ignore[arg-type]


def test_qc_rejects_extra_residue_and_non_protein_atom():
    q = _cloud()
    ref, tgt = _protein("MASP2", q), _protein("T", q)
    keys = sorted(ref.residues)
    frozen = [f"B:{k[1]}:" for k in keys[:-1]]                        # last residue is NOT in the frozen list
    pairs = list(zip(keys, keys))
    fit = iterative_fit(q, q, 2.0, 5, 6)
    atoms = [{"reference": f"B:{k[1]}:", "target": f"B:{k[1]}:", "atom": "CA"} for k in keys]
    with pytest.raises(qc.AlignmentQCError, match="outside the frozen"):
        qc.check_alignment(frozen, ref, tgt, pairs, fit, atoms, CFG)
    frozen = [f"B:{k[1]}:" for k in keys]
    tgt.atoms.append({"role": "ligand"})
    with pytest.raises(qc.AlignmentQCError, match="non-protein"):
        qc.check_alignment(frozen, ref, tgt, pairs, fit, atoms, CFG)
    tgt.atoms.pop()
    bad = atoms + [{"reference": "B:100:", "target": "B:100:", "atom": "CB"}]
    with pytest.raises(qc.AlignmentQCError, match="fit atom"):
        qc.check_alignment(frozen, ref, tgt, pairs, fit, bad, CFG)
    ok = qc.check_alignment(frozen, ref, tgt, pairs, fit, atoms, CFG)
    assert ok["complete"] and ok["missing_reference_residues"] == []


def test_independence_of_starting_frame():
    q = _cloud()
    p = apply(_rot(9), np.array([30.0, 5, -2]), q) + np.random.default_rng(2).normal(scale=0.3, size=q.shape)
    fit = iterative_fit(p, q, 2.0, 5, 6)
    res = qc.independence(p, q, fit, CFG)
    assert res["passed"] and res["random_motion_max_difference"] < 1e-6


def test_pair_metrics_self_alignment_and_identity():
    q = _cloud()
    ref, tgt = _protein("MASP2", q), _protein("T", q, resname="HIP", r=_rot(4), t=np.array([1.0, 2, 3]))
    keys = sorted(ref.residues)
    fit = iterative_fit(tgt.coords(keys, "CA"), ref.coords(keys, "CA"), 2.0, 5, 6)
    m = pair_metrics(ref, tgt, keys, keys, fit, 19, CFG)
    assert m["ca_rmsd_all_mapped"] < 1e-6 and m["backbone_rmsd_all_mapped"] < 1e-6
    assert m["coverage_percent"] == 100.0 and m["n_identical"] == 0          # ALA vs HIS
    assert m["fraction_within_1A"] == 1.0
    assert blosum("HIP", "HIS") == blosum("HIS", "HIS")


def test_pairs_within_min_outlier_distance_are_never_rejected():
    q = _cloud()
    p = q + np.random.default_rng(7).normal(scale=0.05, size=q.shape)    # very tight core
    p[3] += np.array([1.0, 0.0, 0.0])                                    # 1 A off: > 2 x RMSD, < 1.5 A
    assert 3 in iterative_fit(p, q, 2.0, 5, 6)["rejected"]
    fit = iterative_fit(p, q, 2.0, 5, 6, 1.5)
    assert fit["rejected"] == [] and fit["history"][0]["cutoff"] == 1.5


# --------------------------------------------------------------------------- MAEGZ in the MASP-2 frame (D74)

class _FakeBridge:
    """Stands in for the Schrödinger bridge: writes nothing, returns C-alphas moved by (r, t) plus ``shift``."""

    def __init__(self, tgt: Protein, r: np.ndarray, t: np.ndarray, shift: float = 0.0, after: dict | None = None):
        self.tgt, self.r, self.t, self.shift = tgt, r, t, shift
        self.counts = {"n_atoms": 10, "n_bonds": 9, "n_disulfides": 1}
        self.after = after or self.counts

    def run_module(self, module, payload, timeout=None):
        assert module == "align_transform"
        Path(payload["output"]).write_bytes(b"x")
        ca = [{"chain": k[0], "resnum": k[1], "icode": k[2],
               "xyz": list(self.r @ np.array(v["atoms"]["CA"]) + self.t + self.shift)}
              for k, v in self.tgt.residues.items()]
        return {"before": self.counts, "after": self.after, "write_read_max_difference": 0.0, "ca": ca}


def _maegz_target(tmp_path):
    tgt = _protein("TGT", _cloud(8))
    tgt.prep_dir = tmp_path / "run1"
    tgt.prep_dir.mkdir()
    tgt.prepared_maegz.write_bytes(b"m")
    return tgt


def test_prepared_maegz_path(tmp_path):
    tgt = _maegz_target(tmp_path)
    assert tgt.prepared_maegz == tmp_path / "run1" / "TGT_XXXX_prepared_run1.maegz"


def test_aligned_maegz_passes_frame_check(tmp_path):
    from protease_pockets.align.maegz import write_aligned_maegz
    tgt, r, t = _maegz_target(tmp_path), _rot(3), np.array([1.0, -2.0, 3.0])
    out = write_aligned_maegz(_FakeBridge(tgt, r, t), tmp_path, tgt, r, t, "MASP2 TEST")
    assert out["file"] == "TGT_XXXX_in_MASP2_frame.maegz"
    assert out["n_disulfides"] == 1 and out["frame_check_max_difference"] < 1e-9


def test_aligned_maegz_rejects_wrong_frame(tmp_path):
    from protease_pockets.align.maegz import write_aligned_maegz
    tgt, r, t = _maegz_target(tmp_path), _rot(3), np.zeros(3)
    with pytest.raises(qc.AlignmentQCError, match="off the MASP-2 frame"):
        write_aligned_maegz(_FakeBridge(tgt, r, t, shift=0.01), tmp_path, tgt, r, t, "MASP2 TEST")


def test_aligned_maegz_rejects_lost_bonds(tmp_path):
    from protease_pockets.align.maegz import write_aligned_maegz
    tgt, r, t = _maegz_target(tmp_path), np.eye(3), np.zeros(3)
    lost = {"n_atoms": 10, "n_bonds": 8, "n_disulfides": 0}
    with pytest.raises(qc.AlignmentQCError, match="changed chemically"):
        write_aligned_maegz(_FakeBridge(tgt, r, t, after=lost), tmp_path, tgt, r, t, "MASP2 TEST")
