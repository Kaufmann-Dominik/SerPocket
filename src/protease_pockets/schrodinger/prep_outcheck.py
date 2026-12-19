"""Report on a prepared structure (runs under ``$SCHRODINGER/run python3``). Generic: no residue numbers in code.

Input JSON: ``refined`` (maegz), ``start`` (cleaned maegz), ``refine_log``, ``plan``, ``force_field``, ``out_txt``,
optional ``energy`` (bool) and ``workdir``.

Reports (text + structured result):
* catalytic triad (UniProt positions from the plan): final residue names, PROPKA pKa, key distances, flags
* protonation states of His/Asp/Glu/Lys/Cys, flagged when doubly protonated / neutral / pKa near the reference pH
* Asn/Gln/His flips with the H-bond partners of the flipped amide
* metals, ligand formal charge, waters before/after, minimiser RMSD and energy
* OPLS single-point energy (bmin) with the same OPLS version as the refinement
"""

from __future__ import annotations

import os
import re
import subprocess
import tempfile

import numpy as np
from schrodinger import structure

from .prep_common import (WATER, find_ligand, heavy, min_dist, polymer_residues, residue_label, run_main, xyz)

LOGLINE = re.compile(r"^\s*(\w):(ASN|GLN|HIS|ASP|GLU|LYS|CYS|TYR)\s+(\d+)\s*(\w*:?\s?\w*)?\s*->\s*(.+?)\s*$")
PKA = re.compile(r"pKa = ([0-9.]+)")
SPECIAL = ("HID", "HIE", "HIP", "ASH", "GLH", "LYN", "CYM", "TYM")


def parse_refine_log(path: str):
    """ProtAssign decisions: [(chain, resname, number, decision, pKa)]."""
    out = []
    for line in open(path):
        m = LOGLINE.match(line)
        if m and ": HH" not in line:
            k = PKA.search(m.group(5))
            out.append((m.group(1), m.group(2), int(m.group(3)), m.group(5).split("(")[0].strip(),
                        float(k.group(1)) if k else None))
    return out


def _atom(res, name):
    return next((a for a in res.atom if a.pdbname.strip() == name), None)


def _dist(a, b):
    return float(np.linalg.norm(np.array(a.xyz) - np.array(b.xyz))) if a is not None and b is not None else None


def triad_report(st, plan, decisions, ph):
    """Final state and geometry of the catalytic triad (UniProt positions from the plan, one chain per mature chain)."""
    res = {}
    for k, pos in plan["triad"].items():
        if pos is None:
            continue
        cands = [r for r in polymer_residues(st) if r.resnum == pos]
        if cands:
            res[k] = cands[0]
    info = {"positions": plan["triad"], "residues": {}}
    pk = {(n, c): (d, p) for c, name, n, d, p in decisions}
    for k, r in res.items():
        d, p = pk.get((r.resnum, r.chain), (None, None))
        info["residues"][k] = {"label": residue_label(r), "name": r.pdbres.strip(), "decision": d, "pKa": p}
    H, D, S = res.get("H"), res.get("D"), res.get("S")
    geo = {}
    if H and S:
        geo["His NE2 - Ser OG (A)"] = _dist(_atom(H, "NE2"), _atom(S, "OG"))
    if H and D:
        geo["His ND1 - Asp OD1 (A)"] = _dist(_atom(H, "ND1"), _atom(D, "OD1"))
        geo["His ND1 - Asp OD2 (A)"] = _dist(_atom(H, "ND1"), _atom(D, "OD2"))
    info["geometry"] = {k: (round(v, 2) if v is not None else None) for k, v in geo.items()}
    flags = []
    if H is not None and H.pdbres.strip() == "HIP":
        flags.append(f"catalytic His {residue_label(H)} is doubly protonated (HIP)")
    if D is not None and D.pdbres.strip() == "ASH":
        flags.append(f"catalytic Asp {residue_label(D)} is neutral (ASH)")
    for k, r in res.items():
        p = info["residues"][k]["pKa"]
        if p is not None and abs(p - ph) < 1.0 and k != "S":
            flags.append(f"{residue_label(r)}: pKa {p} within 1 unit of pH {ph}")
    info["flags"] = flags
    return info


def flip_partners(st, res, cutoff=3.3):
    """Heavy N/O atoms of other residues within cutoff of the amide O/N of a (flipped) Asn/Gln."""
    names = ("OD1", "ND2") if res.pdbres.strip() == "ASN" else ("OE1", "NE2")
    out = []
    own = {a.index for a in res.atom}
    others = [a for a in st.atom if a.index not in own and a.element in ("N", "O")]
    for n in names:
        a = _atom(res, n)
        if a is None:
            continue
        for o in others:
            d = _dist(a, o)
            if d is not None and d <= cutoff:
                out.append(f"{n}...{o.pdbres.strip()}{o.resnum}{o.chain}:{o.pdbname.strip()} {d:.2f}")
    return out


def report(payload: dict) -> dict:
    refined = next(structure.StructureReader(payload["refined"]))
    start = next(structure.StructureReader(payload["start"]))
    plan = payload["plan"]
    ph = payload.get("reference_ph", 7.4)
    decisions = parse_refine_log(payload["refine_log"])
    ligand, _ = find_ligand(refined, plan["het_groups"], plan.get("ligand"))
    lig_xyz = xyz([a for a in ligand.atom if a.atomic_number > 1]) if ligand is not None else None
    resmap = {(r.chain, r.resnum, r.inscode.strip()): r for r in refined.residue}
    p = refined.property
    L = ["== Refinement =="]
    L.append(f"  force field requested: {payload['force_field']}")
    L.append(f"  minimiser: RMSD {p.get('r_ppw_minimizer_rmsd')} A, energy {p.get('r_ppw_minimizer_energy')} kcal/mol")
    if ligand is not None:
        L.append(f"  ligand {residue_label(ligand)} formal charge: {sum(a.formal_charge for a in ligand.atom):+d}")

    tri = triad_report(refined, plan, decisions, ph)
    L.append("== Catalytic triad (UniProt positions from the plan; REPORT ONLY, no forcing) ==")
    for k, v in tri["residues"].items():
        L.append(f"  {k}: {v['label']} as {v['name']}" + (f", ProtAssign: {v['decision']}" if v["decision"] else "")
                 + (f" (pKa {v['pKa']})" if v["pKa"] is not None else ""))
    for k, v in tri["geometry"].items():
        L.append(f"  {k}: {v}")
    for f in tri["flags"]:
        L.append(f"  <-- {f}")

    L.append(f"== Protonation states of His / Asp / Glu / Lys / Cys (CHECK against crystallisation pH; reference {ph}) ==")
    flagged = []
    for ch, name, num, d, pka in decisions:
        if name not in ("HIS", "ASP", "GLU", "LYS", "CYS"):
            continue
        r = resmap.get((ch, num, ""))
        dist = min_dist(xyz(r.atom), lig_xyz) if (r is not None and lig_xyz is not None) else None
        note = []
        if name == "HIS" and d.startswith("HIP"):
            note.append("doubly protonated")
        if name in ("ASP", "GLU", "LYS") and d.startswith("Neutral"):
            note.append(f"NEUTRAL {name.lower()}")
        if pka is not None and abs(pka - ph) < 1.0 and name != "CYS":
            note.append(f"pKa close to {ph}")
        if dist is not None and dist < 5.0 and note:
            note.append(f"{dist:.1f} A from ligand")
        line = f"  {name}{num}{ch}: {d}" + (f" (pKa {pka})" if pka is not None else "") \
            + (f"  <-- {'; '.join(note)}" if note else "")
        if name == "HIS" or note:
            L.append(line)
        if note:
            flagged.append(line.strip())
    n_ch = sum(1 for _, n, _, d, _ in decisions if n in ("ASP", "GLU") and d.startswith("Charged"))
    L.append(f"  ({n_ch} further Asp/Glu are normally charged and not listed)")
    L.append("== Final residue names in structure ==")
    names = {}
    for r in refined.residue:
        n = r.pdbres.strip()
        if n in ("HIS",) + SPECIAL:
            names.setdefault(n, []).append(f"{r.resnum}{r.chain}")
    for n, v in sorted(names.items()):
        L.append(f"  {n}: {', '.join(v)}")

    L.append("== Asn / Gln flips (CHECK visually; H-bond partners of the flipped group) ==")
    flips = []
    for ch, name, num, d, pka in decisions:
        if name in ("ASN", "GLN", "HIS") and d.lower().startswith("flip"):
            r = resmap.get((ch, num, ""))
            part = flip_partners(refined, r) if (r is not None and name != "HIS") else []
            flips.append({"residue": f"{name}{num}{ch}", "partners": part})
            L.append(f"  {name}{num}{ch}: {d}   <-- FLIPPED" + (f"; partners: {', '.join(part)}" if part else ""))
    if not flips:
        L.append("  none")

    metals = [a for a in refined.atom if a.atomic_number in (3, 11, 12, 19, 20, 25, 26, 27, 28, 29, 30, 48, 80)]
    L.append("== Metals ==")
    L.append("  " + (", ".join(f"{a.element}{a.resnum}{a.chain} charge {a.formal_charge:+d}" for a in metals)
                     or "no metals in structure"))
    w = lambda s: sum(1 for r in s.residue if r.pdbres.strip() in WATER)  # noqa: E731
    L.append("== Water ==")
    L.append(f"  waters before / after: {w(start)} / {w(refined)}")

    result = {"triad": tri, "flips": flips, "flagged": flagged, "waters_before": w(start), "waters_after": w(refined),
              "minimizer_rmsd": p.get("r_ppw_minimizer_rmsd"), "minimizer_energy_kcal": p.get("r_ppw_minimizer_energy"),
              "ligand_charge": sum(a.formal_charge for a in ligand.atom) if ligand is not None else None,
              "metals": [f"{a.element}{a.resnum}{a.chain}" for a in metals]}
    if payload.get("energy"):
        e = bmin_energy(payload["refined"], payload["force_field"], payload.get("workdir") or tempfile.mkdtemp())
        L.append(f"== Energy (bmin single point, {payload['force_field']} = FFLD {e['ffld_version']}) ==")
        L += [f"  {x}" for x in e["lines"]]
        result["energy"] = e
    L.append("")
    L.append("Manual: visual check of all lines marked '<--', flips and binding-site His/Asp/Glu; alternate positions.")
    with open(payload["out_txt"], "w") as fh:
        fh.write("\n".join(L) + "\n")
    result["lines"] = L
    return result


COM = """in.maegz
e-out.mae
 MMOD       0      1      0      0     0.0000     0.0000     0.0000     0.0000
 DEBG      55      0      0      0     0.0000     0.0000     0.0000     0.0000
 FFLD {ffld:>7d}      1      0      0     1.0000     0.0000     1.0000     0.0000
 BDCO       0      0      0      0    89.4427 99999.0000     0.0000     0.0000
 READ       0      0      0      0     0.0000     0.0000     0.0000     0.0000
 ELST       0      0      0      0     0.0000     0.0000     0.0000     0.0000
 CONV       2      0      0      0     0.0500     0.0000     0.0000     0.0000
 MINI       1      0      0      0     0.0000     0.0000     0.0000     0.0000
 END        0      0      0      0     0.0000     0.0000     0.0000     0.0000
"""


def bmin_energy(maegz: str, force_field: str, workdir: str) -> dict:
    """Single-point energy with MacroModel bmin; the FFLD index comes from the force-field name (no guessing)."""
    from schrodinger import forcefield

    version = int(forcefield.opls_name_to_version(force_field))
    os.makedirs(workdir, exist_ok=True)
    import shutil

    shutil.copy(maegz, os.path.join(workdir, "in.maegz"))
    with open(os.path.join(workdir, "e.com"), "w") as fh:
        fh.write(COM.format(ffld=version))
    subprocess.run([os.path.join(os.environ["SCHRODINGER"], "bmin"), "-WAIT", "e"], cwd=workdir, check=True,
                   capture_output=True, text=True)
    txt = open(os.path.join(workdir, "e.log")).read().splitlines()
    try:
        i = next(i for i, x in enumerate(txt) if x.startswith("Total energy:"))
    except StopIteration:
        raise RuntimeError("bmin log has no 'Total energy' block")
    block = []
    for x in txt[i:i + 20]:
        if not x.strip():
            break
        block.append(x.strip())
    m = re.search(r"\(\s*(-?[0-9.]+)\s*kcal/mol", block[0])
    return {"ffld_version": version, "lines": block, "total_kcal": float(m.group(1)) if m else None}


if __name__ == "__main__":
    run_main(report)
