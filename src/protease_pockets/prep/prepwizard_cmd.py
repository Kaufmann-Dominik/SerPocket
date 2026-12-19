"""Mapping of the preparation config to documented ``prepwizard`` command-line flags.

Two stages, as in Maestro's Protein Preparation Wizard:

* ``preprocess`` ("Import and Process"): bond orders, hydrogens, disulfides, side chains, loops, Epik for hets.
  ProtAssign and minimisation are skipped here so that they run once, in the refine stage.
* ``refine`` ("Review/Refine"): H-bond optimisation with water sampling, PROPKA at the reference pH, restrained
  heavy-atom minimisation with the configured OPLS version.

Every flag the pipeline uses is listed here and nowhere else; the force field is always passed explicitly
(the CLI default would be OPLS_2005, decision D9).
"""

from __future__ import annotations

from .config import PrepConfig


def _water_flags(cfg: PrepConfig, stage: str) -> list[str]:
    w = cfg.waters
    if w.policy == "keep_all":
        return ["-keepfarwat"]
    # delete_far
    return ["-preprocess_watdist", f"{w.far_distance:g}"] if stage == "preprocess" else ["-watdist", f"{w.far_distance:g}"]


def preprocess_args(cfg: PrepConfig, inp: str, out: str, fasta: str | None, jobname: str) -> list[str]:
    p = cfg.preprocessing
    a = [inp, out]
    if not p.assign_bond_orders:
        a.append("-nobondorders")
    if not p.add_hydrogens:
        a.append("-retain_h")
    if not p.inspect_disulfides:
        a.append("-no_disulfides")
    if p.fill_side_chains:
        a.append("-fillsidechains")
    if p.fill_loops:
        a.append("-fillloops")
        if fasta:
            a += ["-fasta_file", fasta]
    if p.add_oxt:
        a.append("-addOXT")
    a += ["-max_states", str(p.max_states), "-epik_pH", f"{cfg.reference_ph:g}", "-epik_pHt", f"{cfg.epik_ph_range:g}",
          "-noprotassign", "-norefine"]
    a += _water_flags(cfg, "preprocess")
    a += ["-JOBNAME", jobname, "-HOST", cfg.jobs.host, "-WAIT"]
    return a


def refine_args(cfg: PrepConfig, inp: str, out: str, jobname: str) -> list[str]:
    r = cfg.refinement
    a = [inp, out, "-nopreprocess"]
    if not r.optimise_h_bonds:
        a.append("-noprotassign")
    if r.propka:
        a += ["-propka_pH", f"{cfg.reference_ph:g}"]
        if r.label_pkas:
            a.append("-label_pkas")
    else:
        a.append("-nopropka")
    if r.minimise:
        a += ["-f", cfg.force_field, "-rmsd", f"{r.heavy_atom_rmsd_cutoff:g}"]
    else:
        a.append("-norefine")
    a += _water_flags(cfg, "refine")
    if cfg.waters.policy == "keep_all":
        a += ["-watdist", f"{cfg.waters.far_distance:g}"]
    a += ["-JOBNAME", jobname, "-HOST", cfg.jobs.host, "-WAIT"]
    return a
