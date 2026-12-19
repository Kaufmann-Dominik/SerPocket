"""Static figures of step 5 (PNG 300 dpi + SVG): the pocket matrix and the stability of the ranking.

One sequential blue ramp encodes the position score; identities (proteases, interaction types) are carried by text,
never by colour alone. Surface, ink and grid colours are the ones of the secondary-structure figure.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt                                  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, to_rgb    # noqa: E402
from matplotlib.patches import Patch, Rectangle                  # noqa: E402

from ..secstruct.plot import GRID, INK, INK2, SURFACE, _display, _save   # noqa: E402

# Sequential blue, light -> dark (reference ramp steps 100 ... 650).
RAMP = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#104281"]
CMAP = LinearSegmentedColormap.from_list("position_score", RAMP)
ACCENT, ACCENT_LIGHT = "#2a78d6", "#b7d3f6"
TYPE_ABBR = {"hydrogen_bond": "HB", "aromatic_hydrogen_bond": "aHB", "halogen_bond": "XB", "salt_bridge": "SB",
             "pi_pi": "π", "cation_pi": "cat-π", "hydrophobic": "hyd"}
TYPE_LEGEND = ("HB = hydrogen bond · aHB = aromatic C–H···O/N hydrogen bond · π = π–π stacking · hyd = hydrophobic "
               "contact · vdW = van der Waals contact only")


def _setup() -> None:
    plt.rcParams.update({"font.size": 7, "text.color": INK, "axes.labelcolor": INK2, "xtick.color": INK2,
                         "ytick.color": INK2, "font.family": "DejaVu Sans", "svg.fonttype": "none"})


def _ink_on(color: Any) -> str:
    r, g, b = to_rgb(color)
    lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
    return "#ffffff" if lum < 0.45 else INK


def _contacts(types: list[str]) -> str:
    tags = [TYPE_ABBR[t] for t in types if t in TYPE_ABBR]
    return ", ".join(tags) if tags else ("vdW" if "vdw_contact" in types else "–")


def _res_label(cell: dict[str, Any]) -> str:
    return f"{cell['one']}{cell['res'].split(':')[1]}"


def pocket_partners(residues: list[dict[str, Any]], targets: list[dict[str, Any]], scores: dict[str, float],
                    params: dict[str, float], d_lim: float, ref_pdb: str, out_base: Path) -> list[Path]:
    """19 MASP-2 reference residues (rows) x the other proteases (columns, ordered by score at the defaults)."""
    from .similarity import position_score

    _setup()
    x_res, x_ct, x_d, x0, cw = 0.0, 2.35, 4.75, 5.75, 1.45          # column starts (data units) and cell width
    n_rows = len(residues)
    width = x0 + cw * len(targets)
    fig, ax = plt.subplots(figsize=(width * 0.5, (n_rows + 3.2) * 0.3))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    ax.axis("off")
    hy = -0.75                                                       # header baseline
    for x, txt in ((x_res, "MASP-2 residue\n(chymotrypsin no.)"), (x_ct, "contacts with\nthe ligand"),
                   (x_d + 0.8, "d$_{lig}$\n(Å)")):
        ax.text(x, hy, txt, ha="right" if x > x_d else "left", va="bottom", fontsize=6.5, color=INK2)
    for j, t in enumerate(targets):
        cx = x0 + cw * j + cw / 2
        ax.text(cx, hy - 0.05, f"{t['pdb']}\nscore {scores[t['id']]:.2f}", ha="center", va="bottom", fontsize=6.5,
                color=INK, linespacing=1.25)
        ax.text(cx, hy - 1.3, _display(t["id"]), ha="center", va="bottom", fontsize=6.8, color=INK,
                fontweight="bold")
    for i, r in enumerate(residues):
        y = i
        if i % 2 == 0:
            ax.add_patch(Rectangle((x_res - 0.1, y - 0.5), x0 - 0.15 - x_res + 0.1, 1.0, facecolor="#f2f1ed",
                                   edgecolor="none", zorder=0))
        chymo = f" ({r['chymo']})" if r["chymo"] else " (–)"
        name = ax.text(x_res, y, r["label"], ha="left", va="center", fontsize=7, fontweight="bold")
        ax.annotate(chymo, xycoords=name, xy=(1, 0.5), va="center", ha="left", fontsize=7, color=INK)
        ax.text(x_ct, y, _contacts(r["types"]), ha="left", va="center", fontsize=6.5, color=INK2)
        ax.text(x_d + 0.8, y, f"{r['min_dist']:.2f}", ha="right", va="center", fontsize=6.5, color=INK2)
        for j, t in enumerate(targets):
            c = r["cells"][t["id"]]
            cx = x0 + cw * j
            box = (cx + 0.05, y - 0.45)
            if c["status"] == "unmapped":
                ax.add_patch(Rectangle(box, cw - 0.1, 0.9, facecolor=SURFACE, hatch="////", edgecolor=GRID, lw=0.6))
                ax.text(cx + cw / 2, y, "–", ha="center", va="center", fontsize=8, color=INK2,
                        bbox={"facecolor": SURFACE, "edgecolor": "none", "pad": 0.6})
                continue
            s = position_score(c, r["blosum_self"], params["w"], params["d0"], d_lim)
            fill = CMAP(s)
            outlier = c["status"] == "outlier"
            ax.add_patch(Rectangle(box, cw - 0.1, 0.9, facecolor=fill, edgecolor=INK if outlier else fill,
                                   lw=0.9 if outlier else 0.3, ls=(0, (2.2, 1.4)) if outlier else "-"))
            ink = _ink_on(fill)
            ax.text(cx + cw / 2, y - 0.14, _res_label(c), ha="center", va="center", fontsize=6.6, color=ink,
                    fontweight="bold")
            ax.text(cx + cw / 2, y + 0.22, f"{c['d']:.2f} Å", ha="center", va="center", fontsize=5.4, color=ink)
    ax.set_xlim(x_res - 0.15, width + 0.1)
    ax.set_ylim(n_rows - 0.35, -2.45)
    # colour bar and keys under the matrix
    cax = fig.add_axes((0.40, 0.035, 0.3, 0.012))
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=CMAP, norm=plt.Normalize(0, 1)), cax=cax, orientation="horizontal")
    cb.outline.set_visible(False)
    cb.set_ticks([0, 0.25, 0.5, 0.75, 1.0])
    cb.ax.tick_params(labelsize=6, length=2)
    cb.set_label(f"position score s$_i$  (w = {params['w']:g}, d$_0$ = {params['d0']:g} Å)", fontsize=6.5,
                 color=INK2, labelpad=2)
    handles = [Patch(facecolor=CMAP(0.8), edgecolor=INK, ls=(0, (2.2, 1.4)), lw=0.9,
                     label="dashed = outlier of the fit (still scored)"),
               Patch(facecolor=SURFACE, edgecolor=GRID, hatch="////",
                     label=f"– = no Cα within {d_lim:g} Å (unmapped, s$_i$ = 0)")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.01, 0.0), frameon=False, fontsize=6.3,
               handlelength=1.6)
    fig.text(0.01, 0.065, TYPE_LEGEND, fontsize=6, color=INK2, ha="left")
    fig.suptitle("Pocket residues and their partners", x=0.01, ha="left", fontsize=11, fontweight="bold",
                 color=INK, y=0.995)
    fig.text(0.01, 0.958, f"The {n_rows} residues of the MASP-2 reference pocket ({ref_pdb}) and the residue the pocket "
             "alignment pairs them with in each protease; cell = partner residue (one-letter code, UniProt number) and "
             "its Cα distance to MASP-2,\ncolour = position score s$_i$; columns ordered by the pocket similarity score "
             "at the default setting. d$_{lig}$ = shortest heavy-atom distance between the MASP-2 residue and the "
             "ligand.", fontsize=6.5, color=INK2, ha="left", va="top")
    fig.subplots_adjust(left=0.01, right=0.995, top=0.90, bottom=0.10)
    return _save(fig, out_base)


def ranking_stability(stability: dict[str, dict[str, Any]], sensitivity: list[dict[str, Any]],
                      targets: list[dict[str, Any]], default_rank: dict[str, int], box: dict[str, list[float]],
                      steps: int, params: dict[str, float], controls: list[str], out_base: Path) -> list[Path]:
    """Left: rank span over the whole (w, d0) grid; right: how much each parameter alone reorders the ranking."""
    _setup()
    n = len(targets)
    pdb = {t["id"]: t["pdb"] for t in targets}
    order = sorted(stability, key=lambda t: (stability[t]["median_rank"], -stability[t]["share_rank1"],
                                             default_rank[t]))
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.2, 0.36 * n + 1.9), gridspec_kw={"width_ratios": [2.5, 1]})
    fig.patch.set_facecolor(SURFACE)
    for a in (ax, bx):
        a.set_facecolor(SURFACE)
        for side in ("top", "right", "left"):
            a.spines[side].set_visible(False)
        a.spines["bottom"].set_color(GRID)
    for i, t in enumerate(order):
        st = stability[t]
        ax.barh(i, st["worst_rank"] - st["best_rank"] + 0.8, left=st["best_rank"] - 0.4, height=0.56,
                color=ACCENT_LIGHT, edgecolor="none")
        ax.plot([st["median_rank"]] * 2, [i - 0.34, i + 0.34], color=INK, lw=1.6, solid_capstyle="butt")
        ax.plot(default_rank[t], i, "o", ms=4.2, color=ACCENT, markeredgecolor=SURFACE, markeredgewidth=0.8, zorder=3)
        share = (f"rank 1 in {st['share_rank1']:.0%}" if st["median_rank"] == 1 else
                 f"last in {st['share_last']:.0%}" if st["median_rank"] == n else
                 f"rank {st['median_rank']} in {st['share_median']:.0%}")
        ax.text(n + 0.75, i, f"{share}   ·   score {st['score_min']:.2f}–{st['score_max']:.2f}", va="center",
                ha="left", fontsize=6.8, color=INK2)
    labels = [f"{_display(t)}  {pdb[t]}" + ("  (negative control)" if t in controls else "") for t in order]
    ax.set_yticks(range(n), labels, fontsize=7.2, color=INK)
    ax.tick_params(axis="y", length=0)
    ax.set_xticks(range(1, n + 1))
    ax.set_xlim(0.5, n + 0.5)
    ax.set_ylim(n - 0.4, -0.6)
    ax.set_xlabel("rank (1 = most similar to the MASP-2 pocket)", fontsize=7)
    ax.grid(axis="x", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.set_title("Rank across all settings", loc="left", fontsize=8.5, color=INK, pad=6)
    labels_b = {"w": f"sequence ↔ geometry: w from {box['w'][0]:g} to {box['w'][1]:g}",
                "d0": f"plateau d$_0$ from {box['d0'][0]:g} to {box['d0'][1]:g} Å"}
    vals = [x["share_pairs_swapped"] * 100 for x in sensitivity]
    bx.barh(range(len(sensitivity)), vals, height=0.3, color=ACCENT, edgecolor="none")
    for i, (x, v) in enumerate(zip(sensitivity, vals)):
        bx.text(v + 1, i, f"{v:.0f} %", va="center", ha="left", fontsize=7, color=INK)
        bx.text(0, i - 0.27, labels_b[x["parameter"]], va="bottom", ha="left", fontsize=7, color=INK)
    bx.set_yticks([])
    bx.set_xlim(0, max(50.0, max(vals) * 1.25))
    bx.set_ylim(len(sensitivity) - 0.4, -0.9)
    bx.set_xlabel("protease pairs that swap places (%)", fontsize=7)
    bx.grid(axis="x", color=GRID, lw=0.5)
    bx.set_axisbelow(True)
    bx.set_title("Which parameter turns the ranking?", loc="left", fontsize=8.5, color=INK, pad=6)
    handles = [Patch(facecolor=ACCENT_LIGHT, label="best → worst rank over all settings"),
               plt.Line2D([], [], color=INK, lw=1.6, label="median rank"),
               plt.Line2D([], [], marker="o", ls="", color=ACCENT, ms=4.2,
                          label=f"rank at the default (w = {params['w']:g}, d$_0$ = {params['d0']:g} Å)")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.01, 0.0), ncol=3, frameon=False, fontsize=6.8)
    fig.suptitle("Does the ranking survive the weighting?", x=0.01, ha="left", fontsize=11, fontweight="bold",
                 color=INK, y=0.995)
    n_set = steps * steps
    fig.text(0.01, 0.925, f"The ranking is recomputed for every one of {n_set:,} settings: w from {box['w'][0]:g} to "
             f"{box['w'][1]:g} × d$_0$ from {box['d0'][0]:g} to {box['d0'][1]:g} Å, {steps} steps each (full grid, so "
             "the shares are exact). Right: one parameter runs end to end, the other stays at its default.",
             fontsize=6.8, color=INK2, ha="left", va="top")
    fig.subplots_adjust(left=0.17, right=0.985, top=0.80, bottom=0.2, wspace=0.62)
    return _save(fig, out_base)
