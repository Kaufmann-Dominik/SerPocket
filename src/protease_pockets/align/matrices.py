"""Pairwise 10x10 similarity matrices over the frozen reference positions (Spec 5.5).

For proteins X and Y the positions are the MASP-2 reference positions mapped in both (MASP-2 maps every position to
itself). Y is fitted onto X on those C-alpha pairs with the same rule as the MASP-2 alignments (D52); metrics come from
``metrics.pair_metrics``. Correspondence between two non-reference proteins is taken through MASP-2.
"""

from __future__ import annotations

from typing import Any

from .kabsch import iterative_fit
from .metrics import pair_metrics
from .structures import Key, Protein

FIELDS = ["n_mapped", "ca_rmsd_all_mapped", "ca_rmsd_fit", "backbone_rmsd_all_mapped", "sequence_identity_percent",
          "blosum62_mean", "n_rejected_outliers"]


def build(proteins: dict[str, Protein], maps: dict[str, dict[str, Key | None]], frozen: list[str],
          cfg: dict[str, Any]) -> dict[str, Any]:
    """``maps[target][reference_id]`` = target key or None. Returns {field: {X: {Y: value}}} and the common sets."""
    names = list(proteins)
    f = cfg["fit"]
    out: dict[str, Any] = {k: {x: {} for x in names} for k in FIELDS}
    common: dict[str, dict[str, list[str]]] = {x: {} for x in names}
    for i, x in enumerate(names):
        for y in names[i:]:
            ids = [r for r in frozen if maps[x].get(r) is not None and maps[y].get(r) is not None]
            common[x][y] = common[y][x] = ids
            if len(ids) < max(3, f["min_pairs"]):
                vals = {k: None for k in FIELDS} | {"n_mapped": len(ids)}
            else:
                kx, ky = [maps[x][r] for r in ids], [maps[y][r] for r in ids]
                fit = iterative_fit(proteins[y].coords(ky, "CA"), proteins[x].coords(kx, "CA"), f["outlier_factor"],
                                    f["cycles"], f["min_pairs"], f["min_outlier_distance"])
                vals = pair_metrics(proteins[x], proteins[y], kx, ky, fit, len(frozen), cfg)
            for k in FIELDS:
                out[k][x][y] = out[k][y][x] = vals[k]
    return {"proteins": names, "values": out, "common_positions": common}
