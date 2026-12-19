"""Text/JSON helpers for preparation reports (standard environment)."""

from __future__ import annotations

import re
from typing import Any

LOOP_RE = re.compile(r"^\s+(\w+):(-?\d+)\s+--\s+(\w+):(-?\d+)\s+(\w+)\s*$")
SIDECHAIN_RE = re.compile(r"Side chain atoms missing for (\w+) (\w+):(-?\d+)\w*:\s+(.+)$")


def log_findings(text: str) -> dict[str, Any]:
    """Facts extracted from the prepwizard preprocess log (loops built, accepted clashes, side chains, bond orders)."""
    loops, sidechains, bonds = [], [], []
    clashes_accepted = discarded = 0
    ccd_failures: list[str] = []
    in_bonds = False
    for line in text.splitlines():
        m = LOOP_RE.match(line)
        if m:
            loops.append({"from": f"{m.group(1)}:{m.group(2)}", "to": f"{m.group(3)}:{m.group(4)}", "sequence": m.group(5)})
        m = SIDECHAIN_RE.search(line)
        if m:
            sidechains.append({"residue": f"{m.group(1)} {m.group(2)}:{m.group(3)}", "atoms": m.group(4).split()})
        if "going to accept this model anyway" in line:
            clashes_accepted += 1
        if "Severe clashes still exist, discard this model" in line:
            discarded += 1
        if line.startswith("CCD template assignment failed"):
            ccd_failures.append(line.strip())
        if in_bonds:
            parts = line.split()
            if len(parts) == 3 and all(p.lstrip("-").isdigit() for p in parts):
                bonds.append(line.strip())
                continue
            in_bonds = False
        if "Assigned the following bonds" in line:
            in_bonds = True
    return {"loops_built": loops, "side_chains_rebuilt": sidechains, "loop_models_discarded_for_clashes": discarded,
            "loop_models_accepted_with_clashes": clashes_accepted, "ccd_failures": ccd_failures,
            "bond_orders_assigned_by_geometry": bonds}
