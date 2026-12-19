"""Command-line interface: ``protease-pockets``."""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import typer

from . import __version__
from .config import ConfigError, Settings
from .provenance import setup_logging

app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="Reproducible serine protease pocket comparison pipeline (MASP-2 reference).",
)
log = logging.getLogger("protease_pockets")


@dataclass
class Ctx:
    settings: Settings
    offline: bool
    force: bool
    dry_run: bool
    log_level: str


def _ctx(ctx: typer.Context) -> Ctx:
    return ctx.obj


def _start(ctx: typer.Context, command: str) -> Ctx:
    c = _ctx(ctx)
    path = setup_logging(c.settings.project_root / "logs", command, c.log_level)
    log.info("protease-pockets %s — %s (log: %s)", __version__, command, path)
    return c


def _version(value: bool) -> None:
    if value:
        typer.echo(__version__)
        raise typer.Exit()


@app.callback()
def main(
    ctx: typer.Context,
    config_dir: Optional[Path] = typer.Option(None, help="Configuration directory (default: <project>/config)."),
    offline: bool = typer.Option(False, help="Replay cached API responses only; fail on cache misses."),
    force: bool = typer.Option(False, help="Re-run steps even when their manifests are current."),
    dry_run: bool = typer.Option(False, help="Print Schrödinger commands instead of running them."),
    log_level: str = typer.Option("INFO", help="Logging level."),
    version: bool = typer.Option(False, "--version", callback=_version, is_eager=True, help="Show version."),
) -> None:
    try:
        settings = Settings(config_dir)
    except ConfigError as exc:
        typer.secho(str(exc), fg="red", err=True)
        raise typer.Exit(2)
    ctx.obj = Ctx(settings, offline, force, dry_run, log_level)


# --------------------------------------------------------------------------- Installation check


@app.command("env-report")
def env_report(
    ctx: typer.Context,
    skip_probe: bool = typer.Option(False, help="Skip the Schrödinger Python probe (imports, round trip)."),
) -> None:
    """Check the installation: OS, Python, Schrödinger, licences, file formats, mkdssp and network access."""
    from .env_report import write_report

    c = _start(ctx, "env-report")
    md, js = write_report(c.settings, run_probe=not skip_probe)
    typer.echo(f"wrote {md}\nwrote {js}")


# --------------------------------------------------------------------------- Step 1: proteins and structure selection

TargetOpt = typer.Option(None, "--target", "-t", help="Target id (repeatable); default: all targets.")


def _pipeline(c: Ctx):
    from .pipeline import Pipeline

    return Pipeline(c.settings, offline=c.offline, force=c.force)


@app.command()
def targets(ctx: typer.Context) -> None:
    """Resolve target UniProt entries (domains, mature chain, catalytic triad, isoforms)."""
    c = _start(ctx, "targets")
    out = _pipeline(c).targets()
    typer.echo(f"wrote {out}")


@app.command()
def search(ctx: typer.Context, target: Optional[list[str]] = TargetOpt) -> None:
    """Search RCSB by UniProt accession and fetch Tier A metadata for every entry."""
    c = _start(ctx, "search")
    for p in _pipeline(c).search(target):
        typer.echo(f"wrote {p}")


@app.command()
def fetch(ctx: typer.Context, target: Optional[list[str]] = TargetOpt) -> None:
    """Pre-screen Tier A metadata and download Tier B mmCIF + validation reports (immutable)."""
    c = _start(ctx, "fetch")
    for p in _pipeline(c).fetch(target):
        typer.echo(f"wrote {p}")


@app.command()
def annotate(ctx: typer.Context, target: Optional[list[str]] = TargetOpt) -> None:
    """Structure-level analysis: identity, activation, triad, ligands, pocket quality."""
    c = _start(ctx, "annotate")
    for p in _pipeline(c).annotate(target):
        typer.echo(f"wrote {p}")


@app.command()
def evidence(ctx: typer.Context, target: Optional[list[str]] = TargetOpt) -> None:
    """Affinity evidence (RCSB, ChEMBL, BindingDB, curated literature) and drug-development status."""
    c = _start(ctx, "evidence")
    for p in _pipeline(c).evidence(target):
        typer.echo(f"wrote {p}")


@app.command()
def rank(ctx: typer.Context, target: Optional[list[str]] = TargetOpt) -> None:
    """Hard eligibility, weighted scores, robustness analysis and shortlist per target."""
    c = _start(ctx, "rank")
    for p in _pipeline(c).rank(target):
        typer.echo(f"wrote {p}")


@app.command()
def report(ctx: typer.Context, stage: str = typer.Option("selection", help="Report to generate.")) -> None:
    """Write reports/structure_selection/* (CSV tables, selected_structures.yaml, Markdown report)."""
    c = _start(ctx, "report")
    if stage != "selection":
        typer.secho(f"report stage {stage!r} is not implemented yet (Stage 1 provides 'selection')", fg="red", err=True)
        raise typer.Exit(2)
    for p in _pipeline(c).report():
        typer.echo(f"wrote {p}")


@app.command("validate-selection")
def validate_selection(ctx: typer.Context) -> None:
    """Require an approved structure for every target (config/curation/selection_review.yaml); fill data/selected/."""
    c = _start(ctx, "validate-selection")
    ok, problems, out = _pipeline(c).validate_selection()
    if not ok:
        for p in problems:
            typer.secho(f"  - {p}", fg="yellow")
        typer.secho("Selection NOT validated: curation review incomplete.", fg="red", err=True)
        raise typer.Exit(1)
    typer.echo(f"selection validated; wrote {out}")


@app.command("run")
def run_stage(ctx: typer.Context, stage: int = typer.Option(1, help="Stage to run (only 1 = structure selection)."),
              target: Optional[list[str]] = TargetOpt) -> None:
    """Step 1: targets → search → fetch → annotate → evidence → rank → report (resumable)."""
    if stage != 1:
        typer.secho("only stage 1 is implemented", fg="red", err=True)
        raise typer.Exit(2)
    c = _start(ctx, "run-stage1")
    p = _pipeline(c)
    p.targets()
    p.search(target)
    p.fetch(target)
    p.annotate(target)
    p.evidence(target)
    p.rank(target)
    for out in p.report():
        typer.echo(f"wrote {out}")


# --------------------------------------------------------------------------- Step 2: protein preparation


@app.command()
def prepare(
    ctx: typer.Context,
    target: str = typer.Option(..., "--target", "-t", help="Target id, e.g. MASP2 (approved structure from data/selected)."),
    label: str = typer.Option("run1", help="Run label; output goes to data/prepared/<TARGET>/<label>/."),
    cif: Optional[Path] = typer.Option(None, help="Prepare this mmCIF instead of the approved structure."),
) -> None:
    """Protein preparation (check → clean → prepwizard preprocess → refine → output check); resumable."""
    from .prep.driver import PrepRun

    c = _start(ctx, "prepare")
    run = PrepRun(c.settings, target, label, offline=c.offline, force=c.force, dry_run=c.dry_run, cif=cif)
    typer.echo(f"prepared complex: {run.run()}")


@app.command("validate-prep")
def validate_prep(
    ctx: typer.Context,
    target: str = typer.Option(..., "--target", "-t", help="Target id, e.g. MASP2."),
    runs: Optional[list[str]] = typer.Option(None, "--run", help="Run labels (repeatable); default: run1 run2."),
) -> None:
    """Validate prepared runs against the original structure and each other; write reports/protein_preparation/."""
    from .prep.report_writer import write_all
    from .prep.validation import Validation

    c = _start(ctx, "validate-prep")
    labels = list(runs) if runs else ["run1", "run2"]
    v = Validation(c.settings, target, labels, dry_run=c.dry_run)
    result = v.run()
    out_dir = c.settings.reports_dir / "protein_preparation"
    typer.echo(f"wrote {v.write(result, out_dir)}")
    for p in write_all(v.cfg, result, v.runs, labels[0], out_dir):
        typer.echo(f"wrote {p}")
    typer.echo(f"{result['n_checks'] - result['n_failed']}/{result['n_checks']} checks passed")
    if not result["all_checks_passed"]:
        raise typer.Exit(1)


@app.command("prep-summary")
def prep_summary(
    ctx: typer.Context,
    label: str = typer.Option("run1", help="Reference run label."),
) -> None:
    """Summary over all prepared targets (validation, QC flags, exports, deviations)."""
    from .prep import summary

    c = _start(ctx, "prep-summary")
    ids = sorted((p.name for p in (c.settings.data_dir / "prepared").iterdir() if p.is_dir()),
                 key=lambda t: (t != "MASP2", t))
    for p in summary.write(c.settings, summary.collect(c.settings, ids, label), c.settings.reports_dir / "protein_preparation"):
        typer.echo(f"wrote {p}")


# --------------------------------------------------------------------------- Step 3: MASP-2 pocket definition


@app.command()
def pocket(
    ctx: typer.Context,
    target: Optional[str] = typer.Option(None, "--target", "-t", help="Target id (default: config/pockets/default.yaml)."),
    label: str = typer.Option("run1", "--run", help="Preparation run to analyse (data/prepared/<TARGET>/<run>/)."),
) -> None:
    """Step 3: interactions, pocket definitions (direct/extended/functional), reference residue list, report."""
    from .pocket.driver import PocketRun

    c = _start(ctx, "pocket")
    run = PocketRun(c.settings, target, label, dry_run=c.dry_run)
    typer.echo(f"pocket outputs: {run.run()}")


# --------------------------------------------------------------------------- Step 4: pocket alignment


@app.command()
def align(
    ctx: typer.Context,
    label: Optional[str] = typer.Option(None, "--run", help="Preparation run of the nine targets (default: config)."),
    maegz_only: bool = typer.Option(False, "--maegz-only",
                                    help="Only write <T>_<PDB>_in_MASP2_frame.maegz from the existing alignment.json."),
) -> None:
    """Step 4: seed, nearest-C-alpha correspondence, pocket-only Kabsch fit, metrics, matrices, report."""
    from .align.driver import AlignRun

    c = _start(ctx, "align")
    run = AlignRun(c.settings, label, dry_run=c.dry_run)
    if maegz_only:
        typer.echo(f"MAEGZ manifest: {run.retrofit_maegz()}")
        return
    typer.echo(f"alignment outputs: {run.run()}")


# --------------------------------------------------------------------------- Step 5: score and figures


@app.command()
def secstruct(
    ctx: typer.Context,
    targets: Optional[list[str]] = typer.Option(None, "--target", "-t", help="Target id (repeatable; default: all)."),
    label: Optional[str] = typer.Option(None, "--run", help="Preparation run (default: config)."),
    plot: bool = typer.Option(True, help="Draw reports/figures/secondary_structure_tracks."),
    plot_only: bool = typer.Option(False, help="Only redraw the figure from the existing DSSP outputs."),
) -> None:
    """Step 5: DSSP secondary structure of the prepared receptors, loops, figure secondary_structure_tracks."""
    from .secstruct.driver import SecStructRun

    c = _start(ctx, "secstruct")
    run = SecStructRun(c.settings, label)
    if not plot_only:
        typer.echo(f"secondary structure outputs: {run.run(list(targets) if targets else None)}")
    if plot or plot_only:
        for p in run.plot():
            typer.echo(f"wrote {p}")


@app.command()
def score(ctx: typer.Context) -> None:
    """Step 5: pocket similarity score, its stability over (w, d0), figures pocket_partners + ranking_stability."""
    from .score.driver import ScoreRun

    c = _start(ctx, "score")
    paths, rows = ScoreRun(c.settings).run()
    for p in paths:
        typer.echo(f"wrote {p}")
    typer.echo("pocket similarity score at the defaults:")
    for r in rows:
        typer.echo(f"  {r['rank']}. {r['target']:<13} {r['pdb_id']}  {r['score']:.3f}")


def run() -> None:  # pragma: no cover
    app()
