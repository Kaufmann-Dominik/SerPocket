"""Figure of the DSSP results (D73): SP-domain tracks of all proteases.

Static report figure (PNG 300 dpi + SVG). Colours: the first three slots of the dataviz reference palette (validated
all-pairs for colour-vision deficiency) for alpha-helix, beta-strand and 3-10 helix; PPII is a hatched neutral,
every other loop state a light neutral. Identity is never colour alone: legend, hatching, amino acid letters.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                        # noqa: E402
from matplotlib.patches import Patch, Rectangle         # noqa: E402

THREE2ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
             "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
             "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}
NAMED = ["60-loop", "99-loop", "170-loop", "186-loop", "220-loop"]
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#d9d7d0"
STYLE = {                                              # dssp8 -> (fill, hatch, legend label)
    "H": ("#2a78d6", None, "α-helix (H)"),
    "E": ("#eb6834", None, "β-strand (E)"),
    "G": ("#1baf7a", None, "3₁₀-helix (G, loop)"),
    "P": ("#c9c7c0", "////", "PPII (P, loop)"),
}
LOOP_FILL = ("#e9e7e1", None, "other loop states (I, B, T, S, –)")
MISSING = ("#ffffff", None, "no DSSP state")


def _style(state: str) -> tuple[str, str | None, str]:
    if state == "":
        return MISSING
    return STYLE.get(state, LOOP_FILL)


def load_target(out_dir: Path, target: str) -> dict[str, Any]:
    rows = [r for r in csv.DictReader(open(out_dir / target / "dssp_residues.csv")) if r["in_sp_domain"] == "True"]
    loops = list(csv.DictReader(open(out_dir / target / "loops.csv")))
    return {"rows": rows, "loops": loops}


def _setup(fig) -> None:
    fig.patch.set_facecolor(SURFACE)
    plt.rcParams.update({"font.size": 8, "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2,
                         "ytick.color": INK2, "font.family": "DejaVu Sans"})


def _legend(ax, extra: list[Any]) -> None:
    handles = [Patch(facecolor=f, hatch=h, edgecolor=INK2 if h else f, label=lab) for f, h, lab in
               [STYLE["H"], STYLE["E"], STYLE["G"], STYLE["P"], LOOP_FILL]] + extra
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=4, frameon=False, fontsize=7,
              handlelength=1.6, columnspacing=1.4)


TRIAD_LOOPS = ("60-loop", "99-loop", "186-loop")      # their anchors are the triad His, Asp and Ser


def _index_of(rows: list[dict[str, str]], rid: str) -> int:
    chain, num, icode = (rid.split(":") + ["", "", ""])[:3]
    for i, r in enumerate(rows):
        if r["chain"] == chain and r["resnum"] == num and r["icode"] == icode:
            return i
    raise ValueError(f"residue {rid!r} not found")


def tracks(data: dict[str, dict[str, Any]], prov: dict[str, Any], out_base: Path, aln: dict[str, Any]) -> list[Path]:
    """MASP-2 versus each other protease over the whole SP domain, one panel per pair, in the columns of their
    pairwise structure-based alignment (secstruct/structalign), i.e. exactly as the alignment was computed.

    One box per residue with its amino acid letter, coloured by DSSP state; a gap line where one side has no residue;
    faded: residues of the other protease under a MASP-2 gap or more than `max_d` from their aligned MASP-2 residue; named loops bracketed (MASP-2 above, the
    other protease below); MASP-2 UniProt numbers above, the other protease's numbers below; grey lines = triad.
    """
    ref = aln["ref"]
    others = [t for t in data if t != ref]
    width = max(len(aln["pairs"][t]) for t in others)
    cell_in = 0.12
    fig, axes = plt.subplots(len(others), 1, figsize=((width + 8) * cell_in, 1.45 * len(others) + 1.2),
                             squeeze=False)
    _setup(fig)
    ref_rows = data[ref]["rows"]
    ref_triad = {_index_of(ref_rows, prov["targets"][ref]["named_loops"][n]["anchor"]) for n in TRIAD_LOOPS}
    h = 0.5
    for ax, t in zip(axes[:, 0], others):
        ax.set_facecolor(SURFACE)
        ax.axis("off")
        cols = aln["pairs"][t]
        rows_t = data[t]["rows"]
        named = {ref: prov["targets"][ref]["named_loops"], t: prov["targets"][t]["named_loops"]}
        xs: dict[str, dict[int, int]] = {ref: {}, t: {}}
        for x, c in enumerate(cols):
            far = c["ref"] is not None and c["tgt"] is not None and c["d"] > aln["max_d"]
            if c["ref"] in ref_triad:
                ax.plot([x + 0.46, x + 0.46], [-0.75, 1.75], color=GRID, lw=0.8, zorder=0)
            for y, side, tt, rows in ((1.0, "ref", ref, ref_rows), (0.0, "tgt", t, rows_t)):
                i = c[side]
                if i is None:
                    ax.plot([x + 0.05, x + 0.87], [y, y], color=GRID, lw=0.8, zorder=0)
                    continue
                xs[tt][i] = x
                r = rows[i]
                fill, hatch, _ = _style(r["dssp8"])
                alpha = 0.3 if side == "tgt" and (far or c["ref"] is None) else 1.0
                ax.add_patch(Rectangle((x, y - h / 2), 0.92, h, facecolor=fill, hatch=hatch, alpha=alpha,
                                       edgecolor=INK2 if hatch else (GRID if fill == "#ffffff" else fill), lw=0.3))
                dark = r["dssp8"] in ("H", "E") and alpha == 1.0
                pocket = _pocket_mark(r, side, c, ref_rows)
                ax.text(x + 0.46, y, THREE2ONE.get(r["resname"], "X"), ha="center", va="center", fontsize=5.2,
                        color="#ffffff" if dark else (INK if alpha == 1.0 else INK2),
                        fontweight="bold" if pocket else "normal", zorder=3)
                if pocket:
                    ax.plot(x + 0.46, y + (h / 2 + 0.1 if y == 1.0 else -h / 2 - 0.1), marker="v" if y == 1.0
                            else "^", ms=2.6, color=INK, zorder=4)
                if r["icode"] == "" and int(r["resnum"]) % 10 == 0:
                    ax.text(x + 0.46, y + (0.58 if y == 1.0 else -0.58), r["resnum"], ha="center", va="center",
                            fontsize=5.5, color=INK2)
        for y, tt, rows in ((1.0, ref, ref_rows), (0.0, t, rows_t)):
            index = {(r["chain"], r["resnum"], r["icode"]): i for i, r in enumerate(rows)}
            for name in NAMED:
                v = named[tt].get(name)
                if not v or not v.get("start"):
                    continue
                a = xs[tt][index[(v["chain"], *_split(v["start"]))]]
                b = xs[tt][index[(v["chain"], *_split(v["end"]))]]
                yb = y + 0.8 if y == 1.0 else y - 0.8
                tick = -0.06 if y == 1.0 else 0.06
                ax.plot([a + 0.05, a + 0.05, b + 0.87, b + 0.87], [yb + tick, yb, yb, yb + tick], color=INK2, lw=0.6)
                ax.text((a + b + 0.92) / 2, yb + (0.04 if y == 1.0 else -0.04), name, ha="center",
                        va="bottom" if y == 1.0 else "top", fontsize=6, color=INK)
            ax.text(-0.8, y, _display(tt), ha="right", va="center", fontsize=7.5, color=INK)
        n_close = sum(1 for c in cols if c["d"] is not None and c["d"] <= aln["max_d"])
        n_pair = sum(1 for c in cols if c["d"] is not None)
        ax.text(-0.8, 1.9, f"{_display(ref)} {prov['targets'][ref]['pdb_id']}  vs  {_display(t)} "
                f"{prov['targets'][t]['pdb_id']}   ·   {n_close} of {n_pair} aligned pairs within {aln['max_d']:g} Å",
                ha="left", va="center", fontsize=7.5, color=INK)
        ax.set_xlim(-6, width + 1)
        ax.set_ylim(-1.15, 2.05)
    pdb = prov["pocket_reference"]["pdb_id"]
    handles = [Patch(facecolor=f, hatch=hh, edgecolor=INK2 if hh else f, label=lab) for f, hh, lab in
               [STYLE["H"], STYLE["E"], STYLE["G"], STYLE["P"], LOOP_FILL]]
    handles += [plt.Line2D([], [], marker="^", ls="", color=INK, ms=4, label=f"MASP-2 pocket position ({pdb}); other protease: pocket alignment (step 4) and this alignment agree"),
                Patch(facecolor=LOOP_FILL[0], alpha=0.3, label=f"faded: under a MASP-2 gap or C-alpha > {aln['max_d']:g} Å"),
                plt.Line2D([], [], color=GRID, lw=0.8, label="gap / catalytic triad (vertical)")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.005, 0.995), ncol=8, frameon=False, fontsize=7)
    fig.suptitle("DSSP secondary structure and sequence of the serine-protease domains: MASP-2 vs each protease, "
                 "pairwise structure-based alignment (C-alpha after the global ska superposition of step 4); "
                 "numbers = UniProt (MASP-2 above, other protease below); letters = amino acid",
                 x=0.005, y=1.0 + 0.35 / (1.45 * len(others) + 1.2), ha="left", fontsize=9, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.55 / (1.45 * len(others) + 1.2)))
    return _save(fig, out_base)



def _pocket_mark(r: dict[str, str], side: str, col: dict[str, Any], ref_rows: list[dict[str, str]]) -> bool:
    """Triangle for a pocket position. MASP-2: every reference pocket residue. Other protease: only when the step-4 pair
    (masp2_residue) and the structure-based alignment agree, i.e. its partner MASP-2 residue is in the same column."""
    if r["in_reference_pocket"] != "True":
        return False
    if side == "ref":
        return True
    if col["ref"] is None:
        return False
    m = ref_rows[col["ref"]]
    return r["masp2_residue"] == f"{m['chain']}:{m['resnum']}:{m['icode']}"


def _split(text: str) -> tuple[str, str]:
    num = "".join(ch for ch in text if ch.isdigit() or ch == "-")
    return num, text[len(num):]


DISPLAY = {"MASP2": "MASP-2", "MASP1": "MASP-1", "C1S": "C1s", "CFB": "CFB", "CFD": "CFD", "FXA": "FXa",
           "FXIA": "FXIa", "FXIIA": "FXIIa", "THROMBIN": "Thrombin", "CHYMOTRYPSIN": "Chymotrypsin"}


def _display(t: str) -> str:
    return DISPLAY.get(t, t)


def _save(fig, base: Path) -> list[Path]:
    base.parent.mkdir(parents=True, exist_ok=True)
    out = []
    for ext, kw in (("png", {"dpi": 300}), ("svg", {})):
        p = base.with_suffix(f".{ext}")
        fig.savefig(p, bbox_inches="tight", facecolor=SURFACE, **kw)
        out.append(p)
    plt.close(fig)
    return out


def write_figures(out_dir: Path, report_dir: Path, prov: dict[str, Any], order: list[str],
                  aln: dict[str, Any]) -> list[Path]:
    """`order`: row order top to bottom (reference protease first); `aln`: structure-based alignment onto it."""
    data = {t: load_target(out_dir, t) for t in order if t in prov["targets"]}
    return tracks(data, prov, report_dir / "secondary_structure_tracks", aln)
