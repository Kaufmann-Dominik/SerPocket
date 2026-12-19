"""Atom-resolved protein-ligand interactions of a prepared complex (Spec 4.2); runs under ``$SCHRODINGER/run python3``.

Everything that Schrödinger defines is taken from its validated definitions (``structutils.interactions``):
hydrogen bonds, aromatic C-H...O/N hydrogen bonds, halogen bonds, salt bridges, pi-pi and cation-pi. Hydrophobic and
van-der-Waals contacts use Maestro's contact-ratio criterion ``C = d / (r_i + r_j)`` (atom ``radius`` = vdW radius) and
Maestro's hydrophobic-atom SMARTS (``display_hydrophobic_interactions.py``); there is no static API for them in this
release. Water bridges are built from two hydrogen bonds (ligand-water and water-protein) found with the same criteria.

Input JSON: ``prepared`` (MAEGZ), ``ligand_resname``, ``hbond`` (max_dist, min_donor_angle, min_acceptor_angle or null),
``contacts`` (good_ratio, bad_ratio, ugly_ratio, search_cutoff, hydrophobic_smarts), ``salt_bridge_cutoff``.
No pocket decisions are made here; the project side (``pocket/``) decides what enters a pocket.
"""

from __future__ import annotations

import math

import numpy as np
from schrodinger import structure
from schrodinger.structutils import analyze
from schrodinger.structutils.interactions import hbond, pi, salt_bridge

from .prep_common import WATER, run_main


def _angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    """Angle a-b-c in degrees (vertex b)."""
    v1, v2 = a - b, c - b
    cosv = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosv))))


def _xyz(atom) -> np.ndarray:
    return np.array(atom.xyz)


def atom_info(a) -> dict:
    r = a.getResidue()
    return {"idx": a.index, "chain": a.chain, "resnum": a.resnum, "icode": a.inscode.strip(),
            "resname": a.pdbres.strip(), "name": a.pdbname.strip(), "element": a.element}


def _heavy_neighbors(a) -> list:
    return [n for n in a.bonded_atoms if n.atomic_number > 1]


def hbond_geometry(h, acc) -> dict:
    """D-H...A geometry from coordinates (the API only returns the atom pair)."""
    donors = _heavy_neighbors(h)
    d = donors[0] if donors else None
    geo = {"h_acceptor_distance": round(float(np.linalg.norm(_xyz(h) - _xyz(acc))), 3),
           "donor_atom": d.pdbname.strip() if d is not None else None,
           "acceptor_atom": acc.pdbname.strip()}
    if d is not None:
        geo["donor_acceptor_distance"] = round(float(np.linalg.norm(_xyz(d) - _xyz(acc))), 3)
        geo["donor_angle_D-H...A"] = round(_angle(_xyz(d), _xyz(h), _xyz(acc)), 1)
    xs = _heavy_neighbors(acc)
    if xs:
        geo["acceptor_angle_H...A-X"] = round(min(_angle(_xyz(h), _xyz(acc), _xyz(x)) for x in xs), 1)
    return geo


def _record(kind: str, lig_atoms: list, prot_atoms: list, dist: float, geo: dict) -> dict:
    p0 = prot_atoms[0]
    return {"interaction_type": kind,
            "ligand_atom_idx": [a["idx"] for a in lig_atoms], "ligand_atom": ";".join(a["name"] for a in lig_atoms),
            "protein_atom_idx": [a["idx"] for a in prot_atoms], "protein_chain": p0["chain"],
            "protein_residue_name": p0["resname"], "protein_residue_number": p0["resnum"],
            "protein_icode": p0["icode"], "protein_atom": ";".join(a["name"] for a in prot_atoms),
            "distance_angstrom": round(dist, 3), "geometry_information": geo}


def hydrogen_bond_records(st, lig: set[int], prot: list[int], kind: str, fn, kw: dict) -> list[dict]:
    out = []
    for first, second in ((sorted(lig), prot), (prot, sorted(lig))):
        for h, acc in fn(st, atoms1=first, atoms2=second, **kw):
            lig_is_donor = h.index in lig
            la, pa = (h, acc) if lig_is_donor else (acc, h)
            geo = hbond_geometry(h, acc)
            geo["ligand_role"] = "donor" if lig_is_donor else "acceptor"
            geo["hydrogen_atom"] = h.pdbname.strip()
            geo["_key"] = (h.index, acc.index)
            out.append(_record(kind, [atom_info(la)], [atom_info(pa)], geo["h_acceptor_distance"], geo))
    seen, uniq = set(), []
    for r in out:  # both search directions return the same pair
        key = r["geometry_information"].pop("_key")
        if key not in seen:
            seen.add(key)
            uniq.append(r)
    return uniq


def ring_records(st, lig: set[int], prot: set[int]) -> list[dict]:
    out = []
    for x in pi.find_pi_pi_interactions(st, atoms1=sorted(lig), atoms2=sorted(prot)):
        l, p = (x.ring1, x.ring2) if x.ring1.atoms[0] in lig else (x.ring2, x.ring1)
        out.append(_record("pi_pi", [atom_info(st.atom[i]) for i in l.atoms], [atom_info(st.atom[i]) for i in p.atoms],
                           x.distance, {"geometry": "face_to_face" if x.face_to_face else "edge_to_face",
                                        "ring_plane_angle_deg": round(x.angle, 1),
                                        "centroid_distance": round(x.distance, 3)}))
    seen = set()
    for first, second in ((lig, prot), (prot, lig)):
        for x in pi.find_pi_cation_interactions(st, atoms1=sorted(first), atoms2=sorted(second)):
            cat, ring = x.cation_centroid, x.pi_centroid
            lig_cation = cat.atoms[0] in lig
            key = (tuple(cat.atoms), tuple(ring.atoms))
            if key in seen:
                continue
            seen.add(key)
            lg, pr = (cat, ring) if lig_cation else (ring, cat)
            out.append(_record("cation_pi", [atom_info(st.atom[i]) for i in lg.atoms],
                               [atom_info(st.atom[i]) for i in pr.atoms], x.distance,
                               {"ligand_role": "cation" if lig_cation else "pi_ring",
                                "centroid_distance": round(x.distance, 3), "angle_deg": round(x.angle, 1)}))
    return out


def salt_bridge_records(st, lig: set[int], prot: list[int], cutoff: float) -> list[dict]:
    out, seen = [], set()
    for first, second in ((sorted(lig), prot), (prot, sorted(lig))):
        for an, ca in salt_bridge.get_salt_bridges(st, group1=first, struc2=st, group2=second, cutoff=cutoff):
            if (an.index, ca.index) in seen:
                continue
            seen.add((an.index, ca.index))
            lig_is_anion = an.index in lig
            la, pa = (an, ca) if lig_is_anion else (ca, an)
            d = float(np.linalg.norm(_xyz(an) - _xyz(ca)))
            out.append(_record("salt_bridge", [atom_info(la)], [atom_info(pa)], d,
                               {"ligand_role": "anion" if lig_is_anion else "cation", "anion_atom": an.pdbname.strip(),
                                "cation_atom": ca.pdbname.strip(), "cutoff": cutoff}))
    return out


def contact_records(st, lig: set[int], prot: list[int], water: set[int], hb_pairs: set[tuple[int, int]], cfg: dict):
    """Maestro contact-ratio classes. Hydrophobic and vdW contacts: heavy atoms; unfavourable: all atoms except H-bonds."""
    good, bad, ugly, cut = cfg["good_ratio"], cfg["bad_ratio"], cfg["ugly_ratio"], cfg["search_cutoff"]
    hydro = set(analyze.evaluate_asl(st, "SMARTS." + cfg["hydrophobic_smarts"]))
    la, pa = sorted(lig), prot
    lx = np.array([st.atom[i].xyz for i in la])
    px = np.array([st.atom[i].xyz for i in pa])
    d = np.linalg.norm(lx[:, None, :] - px[None, :, :], axis=2)
    hb_heavy = {frozenset(p) for p in hb_pairs}
    out = []
    for a, b in zip(*np.where(d <= cut)):
        l, p = st.atom[la[a]], st.atom[pa[b]]
        dist = float(d[a, b])
        ratio = dist / (l.radius + p.radius)
        heavy = l.atomic_number > 1 and p.atomic_number > 1
        geo = {"contact_ratio": round(ratio, 3), "ligand_radius": l.radius, "protein_radius": p.radius}
        rec = lambda kind: _record(kind, [atom_info(l)], [atom_info(p)], dist, dict(geo))  # noqa: E731
        if ratio < bad:
            # a hydrogen bond brings H and acceptor (and their heavy partners) closer than the bad ratio by design
            near_hb = any(frozenset((x.index, y.index)) in hb_heavy
                          for x in [l, *l.bonded_atoms] for y in [p, *p.bonded_atoms])
            if not near_hb:
                r = rec("unfavorable_contact")
                r["geometry_information"]["class"] = "ugly" if ratio < ugly else "bad"
                out.append(r)
        elif ratio < good and heavy:
            out.append(rec("vdw_contact"))
            if la[a] in hydro and pa[b] in hydro:
                out.append(rec("hydrophobic"))
    return out


def water_bridges(st, lig: set[int], prot: list[int], waters: list[int], kw: dict) -> list[dict]:
    """Ligand-H2O-protein bridges: both legs are hydrogen bonds by the same criteria (either donor direction)."""
    def legs(group):
        res = {}
        for first, second in ((waters, sorted(group)), (sorted(group), waters)):
            for h, acc in hbond.get_hydrogen_bonds(st, atoms1=first, atoms2=second, **kw):
                w = h if h.index in set(waters) else acc
                other = acc if w is h else h
                res.setdefault((w.chain, w.resnum), {})[(h.index, acc.index)] = (w, other, h, acc)
        return res

    ll, pl = legs(lig), legs(set(prot))
    out = []
    for wkey in sorted(set(ll) & set(pl)):
        for (_, lig_leg) in sorted(ll[wkey].items()):
            for (_, prot_leg) in sorted(pl[wkey].items()):
                w, lat, lh, lacc = lig_leg
                _, pat, ph, pacc = prot_leg
                geo = {"water": f"{w.chain}{w.resnum}", "water_atom_idx": w.index,
                       "ligand_leg": hbond_geometry(lh, lacc), "protein_leg": hbond_geometry(ph, pacc)}
                dist = float(np.linalg.norm(_xyz(lat) - _xyz(pat)))
                out.append(_record("water_bridge", [atom_info(lat)], [atom_info(pat)], dist, geo))
    return out


def sift_bits(st, lig_idx: list[int], prot_idx: list[int]) -> dict:
    """Schrödinger SIFt (J. Med. Chem. 2004, 47, 337): nine bits per receptor residue for the ligand."""
    from schrodinger.structutils import interactionfp as fp

    lig_st = st.extract(lig_idx)
    rec_st = st.extract(prot_idx)
    gen = fp.StructuralInteractionFingerprintGenerator()
    gen.setReceptorStructure(rec_st, "receptor")
    gen.generateFingerprint(lig_st, "ligand", None)
    lo, hi = gen.getMinRes(), gen.getMaxRes()
    rows = []
    for i in range(lo, hi + 1):
        rows.append({"residue_index": i, "residue_id": str(gen.getResidueID(i)),
                     "bits": gen.getFingerprintString(0, i)})
    return {"interaction_names": list(gen.INTERACTION_NAMES), "min_res": lo, "max_res": hi, "rows": rows}


def analyse(payload: dict) -> dict:
    st = structure.StructureReader.read(payload["prepared"])
    lig = set(analyze.evaluate_asl(st, f'res.ptype "{payload["ligand_resname"]}"'))
    if not lig:
        raise RuntimeError(f"ligand {payload['ligand_resname']} not found in {payload['prepared']}")
    prot = analyze.evaluate_asl(st, "protein")
    waters = [a.index for a in st.atom if a.pdbres.strip() in WATER and a.element == "O"]
    kw = {k: v for k, v in payload["hbond"].items() if v is not None}

    recs: list[dict] = []
    hb = hydrogen_bond_records(st, lig, prot, "hydrogen_bond", hbond.get_hydrogen_bonds, kw)
    recs += hb
    recs += hydrogen_bond_records(st, lig, prot, "aromatic_hydrogen_bond", hbond.get_aromatic_hydrogen_bonds, kw)
    recs += hydrogen_bond_records(st, lig, prot, "halogen_bond", hbond.get_halogen_bonds, kw)
    recs += salt_bridge_records(st, lig, prot, payload["salt_bridge_cutoff"])
    recs += ring_records(st, lig, set(prot))
    pairs = {(r["ligand_atom_idx"][0], r["protein_atom_idx"][0]) for r in recs
             if r["interaction_type"] in ("hydrogen_bond", "aromatic_hydrogen_bond")}
    recs += contact_records(st, lig, prot, set(waters), pairs, payload["contacts"])
    recs += water_bridges(st, lig, prot, waters, kw)

    lig_atoms = [atom_info(st.atom[i]) for i in sorted(lig)]
    sift = None
    sift_error = None
    try:
        sift = sift_bits(st, sorted(lig), prot)
    except Exception as exc:  # noqa: BLE001 - reported in the output, never hidden
        sift_error = f"{type(exc).__name__}: {exc}"
    from schrodinger import get_release_name  # noqa: PLC0415

    return {"interactions": recs, "ligand_atoms": lig_atoms, "n_atoms": st.atom_total,
            "hbond_api_arguments": kw, "sift": sift, "sift_error": sift_error,
            "schrodinger_release": get_release_name(), "n_water_atoms": len(waters)}


if __name__ == "__main__":
    run_main(analyse)
