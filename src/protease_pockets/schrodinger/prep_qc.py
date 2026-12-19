"""Quality-control measurements of a prepared complex (Spec 3.3); runs under ``$SCHRODINGER/run python3``.

Measurements only; the project side (``prep/qc.py``) decides what is flagged. Everything that is already a
pass/fail check of the validation (RMSD to the original, ligand identity, disulfides) is not repeated here.

Input JSON: ``prepared`` (MAEGZ), ``original`` (mmCIF), ``plan``, ``clean`` (clean.json), ``radius`` (binding site),
``water_match``, ``clash_overlap``, ``gap_site_distance``.
"""

from __future__ import annotations

import math

import numpy as np
from schrodinger import structure

from .prep_common import THREE2ONE, WATER, find_ligand, heavy, ligand_chain, min_dist, run_main, xyz
from .prep_compare import BASE, Side, clashes, disulfides, protonation, site_keys
from .prep_export import CAPS, METALS, Source, _blank

EXPECTED_VALENCE = {"H": lambda q: 1, "C": lambda q: 4 if q == 0 else None, "N": lambda q: 3 + q, "O": lambda q: 2 + q,
                    "B": lambda q: 3 - q, "F": lambda q: 1, "CL": lambda q: 1, "BR": lambda q: 1, "I": lambda q: 1}


def one_letter(resname: str) -> str:
    return THREE2ONE.get(BASE.get(resname, resname), "X")


def is_poly(res) -> bool:
    return res.isStandardResidue() or res.pdbres.strip() in CAPS


def chains_identity(side: Side, plan: dict) -> list[dict]:
    seq = plan["uniprot_sequence"]
    out = []
    for ch in sorted({r.chain for r in side.res.values()}):
        res = [r for r in side.res.values() if r.chain == ch]
        cmp_ = [(r, seq[r.resnum - 1]) for r in res if 1 <= r.resnum <= len(seq) and r.pdbres.strip() not in CAPS]
        same = sum(one_letter(r.pdbres.strip()) == s for r, s in cmp_)
        out.append({"chain": ch, "n_residues": len(res), "n_compared": len(cmp_),
                    "identity": round(same / len(cmp_), 4) if cmp_ else None,
                    "n_outside_uniprot_sequence": len(res) - len(cmp_),
                    "range": [min(r.resnum for r in res), max(r.resnum for r in res)],
                    "mismatches": [f"{r.pdbres.strip()}{r.resnum}{r.chain}->{s}" for r, s in cmp_
                                   if one_letter(r.pdbres.strip()) != s][:10]})
    return out


def domain_coverage(side: Side, plan: dict) -> dict:
    dom, (lo, hi) = plan.get("sp_domain"), plan["construct"]
    if not dom:
        return {"domain": None}
    want = set(range(max(dom[0], lo), min(dom[1], hi) + 1))
    have = {k[0] for k in side.res}
    return {"domain": dom, "construct": [lo, hi], "n_expected": len(want), "n_present": len(want & have),
            "missing": sorted(want - have)[:40]}


def triad(side: Side, plan: dict) -> dict:
    out = {}
    names = {"H": "HIS", "D": "ASP", "S": "SER"}
    for k, pos in plan["triad"].items():
        if pos is None:
            out[k] = {"position": None, "present": None, "residue": None, "expected": names[k]}
            continue
        r = next((r for key, r in side.res.items() if key[0] == pos), None)
        out[k] = {"position": pos, "present": r is not None, "residue": r.pdbres.strip() if r else None,
                  "type_ok": bool(r) and BASE.get(r.pdbres.strip(), r.pdbres.strip()) == names[k], "expected": names[k]}
    return out


def gaps(side: Side, plan: dict, clean: dict, lig, near: float) -> list[dict]:
    """Internal gaps of the observed structure (UniProt numbers absent from the source), whether Prime built them,
    and how close the residues flanking the gap are to the ligand."""
    removed = set(clean.get("removed_source_chains", []))
    observed = {m["uniprot"] for m in plan["residue_map"] if m["chain"] not in removed}
    lig_xyz = xyz(heavy(lig)) if lig is not None else None
    by_chain: dict[str, dict[int, object]] = {}
    for k, r in side.res.items():
        by_chain.setdefault(r.chain, {})[k[0]] = r
    out = []
    for ch, res in by_chain.items():
        lo, hi = min(res), max(res)
        miss = [n for n in range(lo, hi + 1) if n not in observed]
        runs: list[list[int]] = []
        for n in miss:
            if runs and n == runs[-1][-1] + 1:
                runs[-1].append(n)
            else:
                runs.append([n])
        for run in runs:
            flank = [res.get(run[0] - 1), res.get(run[-1] + 1)]
            dist = min((min_dist(xyz(heavy(f)), lig_xyz) for f in flank if f is not None), default=None) \
                if lig_xyz is not None else None
            out.append({"chain": ch, "first": run[0], "last": run[-1], "n": len(run),
                        "built_by_prime": sum(1 for x in run if x in res),
                        "still_missing": sum(1 for x in run if x not in res),
                        "flank_to_ligand": round(dist, 1) if dist is not None else None,
                        "near_site": dist is not None and dist <= near})
    return out


def valence_report(st) -> dict:
    bad, checked = [], 0
    for a in st.atom:
        el = a.element.upper()
        if el in METALS or el not in EXPECTED_VALENCE:
            continue
        exp = EXPECTED_VALENCE[el](a.formal_charge)
        if exp is None:
            continue
        checked += 1
        got = sum(b.order for b in a.bond)
        if got != exp:
            bad.append(f"{a.pdbres.strip()}{a.resnum}{_blank(a.chain)}:{a.pdbname.strip()} ({el}, charge "
                       f"{a.formal_charge:+d}) valence {got}, expected {exp}")
    return {"n_checked": checked, "n_invalid": len(bad), "examples": bad[:15]}


def covalent_report(st, side: Side, src: Source, src_lig, lig) -> dict:
    lig_idx = {a.index for a in lig.atom} if lig is not None else set()
    out = {"peptide": 0, "disulfide": 0, "ligand_protein": [], "unexpected": []}
    seen = set()
    for b in st.bond:
        a, o = b.atom1, b.atom2
        if (a.chain, a.resnum, a.inscode, a.pdbres) == (o.chain, o.resnum, o.inscode, o.pdbres):
            continue
        if a.element.upper() in METALS or o.element.upper() in METALS:
            continue
        if a.pdbres.strip() in WATER or o.pdbres.strip() in WATER:
            continue
        ra, ro = a.getResidue(), o.getResidue()
        names = {a.pdbname.strip(), o.pdbname.strip()}
        la, lo_ = a.index in lig_idx, o.index in lig_idx
        label = (f"{ra.pdbres.strip()}{ra.resnum}{_blank(ra.chain)}:{a.pdbname.strip()} - "
                 f"{ro.pdbres.strip()}{ro.resnum}{_blank(ro.chain)}:{o.pdbname.strip()}")
        if la and lo_:
            continue                                            # inside a peptide ligand: its own peptide bonds
        if la != lo_:
            lat, pat = (a, o) if la else (o, a)
            d = None
            try:
                key = src.polymer_source(pat.chain, pat.resnum, _blank(pat.inscode))
                sl = next(x for x in src_lig.atom if x.pdbname.strip() == lat.pdbname.strip())
                sp = src.atoms[key][pat.pdbname.strip()]
                d = round(float(np.linalg.norm(np.array(sl.xyz) - np.array(sp.xyz))), 2)
            except (StopIteration, KeyError, TypeError, AttributeError):
                pass
            ok = d is not None and d <= 2.3
            out["ligand_protein"].append({"bond": label, "source_distance": d, "present_in_source": ok})
            if not ok:
                out["unexpected"].append(f"{label}: ligand-protein bond not present in the source (distance {d})")
            continue
        poly = is_poly(ra) and is_poly(ro)
        if poly and names == {"C", "N"} and ra.chain == ro.chain:
            # residues outside the UniProt alignment keep author numbers (e.g. 0B before 1), so a number jump is only
            # suspicious when both residues are aligned (a gap bonded shut)
            ua = src.uniprot.get(src.polymer_source(ra.chain, ra.resnum, _blank(ra.inscode)))
            uo = src.uniprot.get(src.polymer_source(ro.chain, ro.resnum, _blank(ro.inscode)))
            if ua is not None and uo is not None and abs(ua - uo) > 1:
                out["unexpected"].append(f"{label}: peptide bond across a gap (UniProt {ua} - {uo})")
            else:
                out["peptide"] += 1
        elif poly and names == {"SG"} and a.pdbname.strip() == "SG":
            out["disulfide"] += 1
        else:
            out["unexpected"].append(label)
    return out


def ligand_geometry(prep, orig) -> dict:
    """Bond lengths and angles among heavy atoms present in both the prepared and the deposited ligand (by name)."""
    key = lambda x: (x.resnum, _blank(x.inscode), x.pdbname.strip())  # noqa: E731
    om = {key(x): x for x in heavy(orig)}
    pm = {key(x): x for x in heavy(prep)}
    ln, an = [], []
    for k, p in pm.items():
        if k not in om:
            continue
        nb = [n for n in p.bonded_atoms if n.atomic_number > 1 and key(n) in om and n.index != p.index]
        for n in nb:
            if key(n) > k:
                ln.append((abs(np.linalg.norm(np.array(p.xyz) - np.array(n.xyz)) -
                               np.linalg.norm(np.array(om[k].xyz) - np.array(om[key(n)].xyz))), k, key(n)))
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                def ang(c, x, y):
                    u, v = np.array(x.xyz) - np.array(c.xyz), np.array(y.xyz) - np.array(c.xyz)
                    return math.degrees(math.acos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1)))
                an.append((abs(ang(p, nb[i], nb[j]) - ang(om[k], om[key(nb[i])], om[key(nb[j])])), k, key(nb[i]), key(nb[j])))
    fmt = lambda t: "-".join(f"{x[2]}" if isinstance(x, tuple) else "" for x in t[1:])  # noqa: E731
    return {"n_bonds": len(ln), "n_angles": len(an),
            "max_bond_delta": round(max((x[0] for x in ln), default=0.0), 3),
            "max_angle_delta": round(max((x[0] for x in an), default=0.0), 2),
            "worst_bond": fmt(max(ln, default=(0, ()))) if ln else None,
            "worst_angle": fmt(max(an, default=(0, ()))) if an else None}


def site_waters(prep_st, orig_st, lig_p, lig_o, radius: float, match: float) -> dict:
    def oxy(st):
        return [a for r in st.residue if r.pdbres.strip() in WATER for a in r.atom if a.atomic_number == 8]

    po, oo = oxy(prep_st), oxy(orig_st)
    lp, lo_ = xyz(heavy(lig_p)), xyz(heavy(lig_o)) if lig_o is not None else None
    in_o = [w for w in oo if lo_ is not None and min_dist(xyz([w]), lo_) <= radius]
    in_p = [w for w in po if min_dist(xyz([w]), lp) <= radius]
    pp = xyz(po) if po else np.zeros((0, 3))
    lost, retained = [], 0
    for w in in_o:
        d = np.linalg.norm(pp - np.array(w.xyz), axis=1).min() if len(pp) else np.inf
        if d <= match:
            retained += 1
        else:
            lost.append(f"HOH{w.resnum}{_blank(w.chain)} ({d:.1f} A to the nearest prepared water)")
    oo_xyz = xyz(oo) if oo else np.zeros((0, 3))
    new = sum(1 for w in in_p if not len(oo_xyz) or np.linalg.norm(oo_xyz - np.array(w.xyz), axis=1).min() > match)
    return {"radius": radius, "original": len(in_o), "retained": retained, "lost": lost, "prepared": len(in_p),
            "new_in_prepared": new}


def qc(payload: dict) -> dict:
    plan, clean = payload["plan"], payload["clean"]
    prep = Side({"path": payload["prepared"], "kind": "prepared"}, plan)
    st = prep.st
    src = Source(payload["original"], plan, clean)
    chains = {plan["approved_chain"]} if plan.get("copies") else None
    src_lig, _ = find_ligand(src.st, plan["het_groups"], plan.get("ligand"), chains=chains)
    lig = prep.ligand
    skeys = site_keys(prep, payload["radius"])
    site = {(prep.res[k].chain, k[0], k[1]) for k in skeys}
    site |= {(lig.chain, lig.resnum, _blank(lig.inscode))} if not ligand_chain(lig) else {
        (x.chain, x.resnum, _blank(x.inscode)) for x in lig.atom}
    ss = {k for p in disulfides(prep) for k in p}
    out = {"chains": chains_identity(prep, plan), "domain": domain_coverage(prep, plan), "triad": triad(prep, plan),
           "gaps": gaps(prep, plan, clean, lig, payload["gap_site_distance"]), "valence": valence_report(st),
           "site_protonation": [{"residue": f"{BASE.get(r.pdbres.strip(), r.pdbres.strip())}{k[0]}{k[1]}{r.chain}",
                                 "state": protonation(r, k in ss)}
                                for k in skeys if (r := prep.res[k]) and BASE.get(r.pdbres.strip(), r.pdbres.strip())
                                in ("HIS", "ASP", "GLU", "LYS", "CYS", "TYR")],
           "n_site_residues": len(skeys)}
    out["clashes"] = clashes(prep, payload["clash_overlap"], top=8, site=site)
    out["covalent"] = covalent_report(st, prep, src, src_lig, lig)
    if src_lig is not None:
        out["ligand_geometry"] = ligand_geometry(lig, src_lig)
        out["site_waters"] = site_waters(st, src.st, lig, src_lig, payload["radius"], payload["water_match"])
    return out


if __name__ == "__main__":
    run_main(qc)
