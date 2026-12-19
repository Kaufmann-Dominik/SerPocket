"""Annotations of the DSSP residues: reference pocket, Prime-built (D73)."""

from __future__ import annotations

import csv
import io
from pathlib import Path
from typing import Any


Key = tuple[str, int, str]



def prime_built(atom_map_tsv: Path) -> set[Key]:
    keys: set[Key] = set()
    with open(atom_map_tsv, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["origin"] == "built_by_prime" and row["receptor_idx"]:
                keys.add((row["chain"], int(row["resnum"]), row["icode"] or ""))
    return keys


def _parse_rid(text: str) -> Key:
    chain, num, icode = (text.split(":") + [""])[:3]
    return chain, int(num), icode


def reference_pocket(target: str, ref_target: str, ref_yaml: dict[str, Any],
                     correspondence_csv: str | None) -> dict[Key, str]:
    """Residues of `target` in the MASP-2 reference pocket -> MASP-2 residue id.

    MASP-2 itself: the reference list of step 3. Other targets: matched pairs of the step-4 correspondence
    (`correspondence_csv` = file content), with the same condition as the pocket similarity score
    (score/similarity.py): neither `target_residue` nor `fit_status` is "unmapped" and a BLOSUM62 value exists.
    Fit outliers stay matched.
    """
    if target == ref_target:
        return {_parse_rid(r): r for r in ref_yaml["reference_residue_ids"]}
    out: dict[Key, str] = {}
    for row in csv.DictReader(io.StringIO(correspondence_csv or "")):
        if "unmapped" in (row["fit_status"], row["target_residue"]) or not row["blosum62"]:
            continue
        out[_parse_rid(row["target_residue"])] = row["masp2_residue"]
    return out


def disulfides(residues: dict[Key, dict[str, Any]], keys: list[Key], max_sg: float) -> list[tuple[Key, Key]]:
    """Intra-chain disulfides among `keys` (SG-SG distance <= max_sg), in sequence order."""
    cys = [k for k in keys if "SG" in residues[k]["atoms"] and residues[k]["resname"] in ("CYS", "CYX")]
    out = []
    for i, a in enumerate(cys):
        for b in cys[i + 1:]:
            if a[0] == b[0]:
                d = sum((p - q) ** 2 for p, q in zip(residues[a]["atoms"]["SG"], residues[b]["atoms"]["SG"])) ** 0.5
                if d <= max_sg:
                    out.append((a, b))
    return out


def segments(order: list[Key], ss8: dict[Key, str], sse_states: set[str]) -> list[dict[str, Any]]:
    """Split residues (in chain order) into runs of SSE states and loop states (D73).

    A loop is every contiguous stretch whose DSSP state is not in `sse_states` (H and E by default), also a single
    residue. A chain change or a residue without DSSP state (incomplete backbone, ss8 == "") ends a run; such a
    residue belongs to no segment. Loops are numbered L1..Ln from N to C.
    """
    segs: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    n_loop = 0
    for k in order:
        state = ss8[k]
        if state == "":
            cur = None
            continue
        kind = "sse" if state in sse_states else "loop"
        if cur is None or cur["kind"] != kind or cur["keys"][-1][0] != k[0]:
            cur = {"kind": kind, "keys": []}
            if kind == "loop":
                n_loop += 1
                cur["loop_id"] = f"L{n_loop}"
            segs.append(cur)
        cur["keys"].append(k)
    return segs


def segment_index(segs: list[dict[str, Any]]) -> dict[Key, int]:
    return {k: i for i, sg in enumerate(segs) for k in sg["keys"]}


def nearest_asp(residues: dict[Key, dict[str, Any]], his: Key, candidates: list[Key]) -> Key | None:
    """Asp of the triad when plan.json leaves it open: the candidate whose carboxylate O is closest to His ND1."""
    nd1 = residues[his]["atoms"].get("ND1")
    if nd1 is None:
        return None
    best, best_d = None, float("inf")
    for c in candidates:
        for name in ("OD1", "OD2"):
            o = residues[c]["atoms"].get(name)
            if o is not None:
                d = sum((p - q) ** 2 for p, q in zip(o, nd1)) ** 0.5
                if d < best_d:
                    best, best_d = c, d
    return best


def rid(k: Key) -> str:
    return f"{k[0]}:{k[1]}:{k[2]}"


def name_loops(segs: list[dict[str, Any]], ss8: dict[Key, str], anchors: dict[str, Key | None],
               helix_strand_ss: tuple[Key, Key], residues: dict[Key, dict[str, Any]],
               max_sg: float) -> dict[str, dict[str, Any]]:
    """Classic loop names from structural anchors (D73); no residue numbering is used.

    60-loop: loop holding the triad His. 99-loop: loop holding the triad Asp. 170-loop: loop right after the helix
    holding the first Cys of the helix-strand disulfide (Cys168-Cys182), ending at the strand of the second Cys.
    186-loop: loop holding the catalytic Ser. 220-loop: loop holding the partner Cys of the disulfide with one Cys in
    the 186-loop (Cys191-Cys220). An anchor in H/E, a missing anchor or two names on one segment leave the name empty
    and give a note. Returns name -> {"segment": index or None, "anchor": rid, "note": str}.
    """
    idx = segment_index(segs)
    out: dict[str, dict[str, Any]] = {}

    def by_anchor(name: str, key: Key | None, label: str) -> None:
        if key is None:
            out[name] = {"segment": None, "anchor": "", "note": f"{label} not found"}
        elif key not in idx or segs[idx[key]]["kind"] != "loop":
            out[name] = {"segment": None, "anchor": rid(key),
                         "note": f"{label} {rid(key)} lies in {ss8.get(key) or 'no DSSP state'}, not in a loop"}
        else:
            out[name] = {"segment": idx[key], "anchor": rid(key), "note": ""}

    by_anchor("60-loop", anchors.get("His"), "triad His")
    by_anchor("99-loop", anchors.get("Asp"), "triad Asp")

    first, second = helix_strand_ss
    i = idx[first]
    j = i + 1
    if j < len(segs) and segs[j]["kind"] == "loop" and j + 1 < len(segs) and second in segs[j + 1]["keys"]:
        out["170-loop"] = {"segment": j, "anchor": f"{rid(first)}-{rid(second)}", "note": ""}
    else:
        out["170-loop"] = {"segment": None, "anchor": f"{rid(first)}-{rid(second)}",
                           "note": "no single loop between the helix and the strand of the disulfide"}

    by_anchor("186-loop", anchors.get("Ser"), "catalytic Ser")
    s186 = out["186-loop"]["segment"]
    if s186 is None:
        out["220-loop"] = {"segment": None, "anchor": "", "note": "186-loop not assigned"}
    else:
        keys186 = set(segs[s186]["keys"])
        pairs = [(a, b) for a, b in disulfides(residues, list(idx), max_sg) if (a in keys186) != (b in keys186)]
        if len(pairs) != 1:
            out["220-loop"] = {"segment": None, "anchor": "",
                               "note": f"{len(pairs)} disulfides leave the 186-loop (expected 1)"}
        else:
            a, b = pairs[0]
            by_anchor("220-loop", b if a in keys186 else a, "Cys partner of the 186-loop")

    used: dict[int, list[str]] = {}
    for name, v in out.items():
        if v["segment"] is not None:
            used.setdefault(v["segment"], []).append(name)
    for seg, names in used.items():
        if len(names) > 1:
            for n in names:
                out[n]["note"] = f"segment shared by {', '.join(names)}"
                out[n]["segment"] = None
    return out
