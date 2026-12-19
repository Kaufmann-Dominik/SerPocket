"""Compare two structures chemically and structurally (runs under ``$SCHRODINGER/run python3``).

Used for (a) prepared vs. original experimental structure and (b) prepared run vs. prepared run.
Coordinate differences alone are not equivalence, so the result contains RMSDs *and* protonation/tautomer states,
waters, disulfides, side-chain torsions, steric clashes and ligand identity.

Input JSON: ``a``/``b`` = {"path": ..., "kind": "original"|"prepared", "residue_map": [...]} (the per-residue map
from the mmCIF alignment gives the UniProt number of every author residue of an original structure), ``plan`` (het groups, ligand name), ``radius``,
``water_match_distance``, ``chi_report_deg``, ``clash_overlap``, ``out_json`` (optional).
"""

from __future__ import annotations

import math

import numpy as np
from schrodinger import structure
from schrodinger.structutils.interactions import steric_clash

from .prep_common import WATER, find_ligand, heavy, ligand_chain, min_dist, polymer_residues, run_main, xyz

BASE = {"HID": "HIS", "HIE": "HIS", "HIP": "HIS", "ASH": "ASP", "GLH": "GLU", "LYN": "LYS", "CYX": "CYS",
        "CYM": "CYS", "TYM": "TYR"}
CHI = {
    "ARG": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"), ("CB", "CG", "CD", "NE"), ("CG", "CD", "NE", "CZ")],
    "ASN": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
    "ASP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
    "CYS": [("N", "CA", "CB", "SG")],
    "GLN": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"), ("CB", "CG", "CD", "OE1")],
    "GLU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"), ("CB", "CG", "CD", "OE1")],
    "HIS": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "ND1")],
    "ILE": [("N", "CA", "CB", "CG1"), ("CA", "CB", "CG1", "CD1")],
    "LEU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "LYS": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"), ("CB", "CG", "CD", "CE"), ("CG", "CD", "CE", "NZ")],
    "MET": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "SD"), ("CB", "CG", "SD", "CE")],
    "PHE": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "PRO": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD")],
    "SER": [("N", "CA", "CB", "OG")], "THR": [("N", "CA", "CB", "OG1")],
    "TRP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
    "TYR": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")], "VAL": [("N", "CA", "CB", "CG1")],
}
TWOFOLD = {("ASP", 1), ("PHE", 1), ("TYR", 1), ("GLU", 2)}  # chi periodic by 180 deg (equivalent atoms)


def base_name(res) -> str:
    n = res.pdbres.strip()
    return BASE.get(n, n)


class Side:
    """One structure with residues keyed by UniProt number (+ insertion code)."""

    def __init__(self, spec: dict, plan: dict):
        self.spec, self.plan = spec, plan
        self.st = next(structure.StructureReader(spec["path"]))
        self.kind = spec["kind"]
        copies = plan.get("copies")
        lig_chains = {plan["approved_chain"]} if (copies and self.kind == "original") else None
        self.ligand, _ = find_ligand(self.st, plan["het_groups"], plan.get("ligand"), chains=lig_chains)
        skip = ligand_chain(self.ligand)             # a peptide ligand chain is not part of the protein
        chains = set(spec.get("chains") or plan["target_chains"]) if self.kind == "original" else None
        umap = {(m["chain"], m["auth"], m["icode"]): m["uniprot"] for m in spec.get("residue_map", [])}
        self.res = {}
        for r in polymer_residues(self.st, chains):
            if r.chain == skip:
                continue
            if self.kind == "original":
                num = umap.get((r.chain, r.resnum, r.inscode.strip()))
                if num is None:
                    continue                     # outside the UniProt alignment: cannot be matched
                self.res[(num, "")] = r
            else:
                self.res[(r.resnum, r.inscode.strip())] = r

    def atoms(self, res, heavy_only=True):
        return {a.pdbname.strip(): a for a in res.atom if (a.atomic_number > 1 or not heavy_only)}


def kabsch_rmsd(p: np.ndarray, q: np.ndarray) -> float:
    pc, qc = p - p.mean(0), q - q.mean(0)
    u, _, vt = np.linalg.svd(pc.T @ qc)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return float(np.sqrt(((pc @ r - qc) ** 2).sum() / len(p)))


def rmsd(p: np.ndarray, q: np.ndarray) -> float:
    return float(np.sqrt(((p - q) ** 2).sum() / len(p))) if len(p) else float("nan")


def matched_atoms(a: Side, b: Side, keys) -> tuple[list, list, list]:
    """Heavy atoms with identical residue base name and atom name; returns (coords_a, coords_b, labels)."""
    pa, pb, lab = [], [], []
    for k in keys:
        ra, rb = a.res.get(k), b.res.get(k)
        if ra is None or rb is None or base_name(ra) != base_name(rb):
            continue
        aa, ab = a.atoms(ra), b.atoms(rb)
        for n in sorted(set(aa) & set(ab)):
            pa.append(aa[n].xyz)
            pb.append(ab[n].xyz)
            lab.append((k, n))
    return np.array(pa), np.array(pb), lab


def site_keys(a: Side, radius: float) -> list:
    if a.ligand is None:
        return []
    lig = xyz(heavy(a.ligand))
    return sorted(k for k, r in a.res.items() if min_dist(xyz(heavy(r)), lig) <= radius)


def protonation(res, in_disulfide: bool = False) -> str | None:
    """Protonation/tautomer state from explicit hydrogens (independent of residue naming)."""
    n = base_name(res)
    if n == "CYS" and in_disulfide:
        return "CYS-SS"
    at = {a.pdbname.strip(): a for a in res.atom}

    def h_on(*names):
        return sum(1 for nm in names if nm in at for x in at[nm].bonded_atoms if x.atomic_number == 1)

    if not any(a.atomic_number == 1 for a in res.atom):
        return None
    if n == "HIS":
        d, e = h_on("ND1"), h_on("NE2")
        return {(1, 1): "HIP", (1, 0): "HID", (0, 1): "HIE"}.get((d, e), "HIS?")
    if n == "ASP":
        return "ASH" if h_on("OD1", "OD2") else "ASP-"
    if n == "GLU":
        return "GLH" if h_on("OE1", "OE2") else "GLU-"
    if n == "LYS":
        return "LYS+" if h_on("NZ") >= 3 else "LYN"
    if n == "CYS":
        return "CYS-SH" if h_on("SG") else "CYS-S"
    if n == "TYR":
        return "TYR-OH" if h_on("OH") else "TYR-O-"
    return None


def disulfides(a: Side) -> set:
    cys = {k: r for k, r in a.res.items() if base_name(r) == "CYS"}
    sg = {k: next((x for x in r.atom if x.pdbname.strip() == "SG"), None) for k, r in cys.items()}
    keys = sorted(k for k, v in sg.items() if v is not None)
    out = set()
    for i, k1 in enumerate(keys):
        for k2 in keys[i + 1:]:
            if np.linalg.norm(np.array(sg[k1].xyz) - np.array(sg[k2].xyz)) < 2.3:
                out.add((k1, k2))
    return out


def dihedral(p0, p1, p2, p3) -> float:
    b0, b1, b2 = -(p1 - p0), p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return math.degrees(math.atan2(np.cross(b1, v) @ w, v @ w))


def chi_angles(res) -> list:
    at = {a.pdbname.strip(): np.array(a.xyz) for a in res.atom}
    out = []
    for names in CHI.get(base_name(res), []):
        out.append(dihedral(*(at[n] for n in names)) if all(n in at for n in names) else None)
    return out


def torsion_differences(a: Side, b: Side, keys, report_deg: float) -> list:
    rows = []
    for k in keys:
        ra, rb = a.res.get(k), b.res.get(k)
        if ra is None or rb is None or base_name(ra) != base_name(rb):
            continue
        ca, cb = chi_angles(ra), chi_angles(rb)
        worst, which = 0.0, None
        for i, (x, y) in enumerate(zip(ca, cb)):
            if x is None or y is None:
                continue
            d = abs((x - y + 180) % 360 - 180)
            if (base_name(ra), i) in TWOFOLD:
                d = min(d, abs(180 - d))
            if d > worst:
                worst, which = d, i + 1
        if worst > report_deg:
            rows.append({"residue": f"{base_name(ra)}{k[0]}{k[1]}", "chi": which, "delta_deg": round(worst, 1)})
    return sorted(rows, key=lambda r: -r["delta_deg"])


def _hbond_pair(x, y) -> bool:
    """Polar hydrogen next to an N/O/S heavy atom (hydrogen-bond contact) is not a steric clash."""
    for h, o in ((x, y), (y, x)):
        if h.atomic_number == 1 and o.element in ("N", "O", "S") \
                and any(n.element in ("N", "O", "S") for n in h.bonded_atoms):
            return True
    return False


POLAR = ("N", "O", "S")
HBOND_MIN = 2.4      # A: a polar heavy-atom pair at or beyond this distance is hydrogen-bond geometry, not a clash


def is_heavy_clash(x, y, d: float) -> bool:
    """Clash that is not an artefact of explicit hydrogens or of hydrogen bonding: no hydrogen involved, and not a pair of
    polar heavy atoms (N/O/S) at hydrogen-bond distance. Contacts of hydrogens are still reported, but are not counted."""
    if x.atomic_number == 1 or y.atomic_number == 1:
        return False
    return not (x.element in POLAR and y.element in POLAR and d >= HBOND_MIN)


def clashes(a: Side, overlap: float, top: int = 10, site: set | None = None) -> dict:
    """Non-bonded (more than 3 bonds apart) steric clashes; count plus the worst pairs."""
    st = a.st
    found = []
    seen = set()
    for x, y, d in steric_clash.clash_iterator(st, allowable_overlap=overlap):
        if x.index == y.index:
            continue
        key = (min(x.index, y.index), max(x.index, y.index))
        if key in seen:
            continue
        seen.add(key)
        # topological distance <= 3 is bonded geometry, not a clash
        frontier, near = {x.index}, {x.index}
        for _ in range(3):
            frontier = {n.index for i in frontier for n in st.atom[i].bonded_atoms} - near
            near |= frontier
        if y.index in near or _hbond_pair(x, y):
            continue
        found.append((d, x, y))
    found.sort(key=lambda t: t[0])
    lab = lambda at: f"{at.pdbres.strip()}{at.resnum}{at.chain}:{at.pdbname.strip()}"  # noqa: E731
    out = {"count": len(found), "worst": [{"atoms": f"{lab(x)} - {lab(y)}", "distance": round(d, 2)}
                                          for d, x, y in found[:top]]}
    if site is not None:                                   # residues given as (chain, resnum, insertion code)
        hit = [(d, x, y) for d, x, y in found if any((z.chain, z.resnum, z.inscode.strip()) in site for z in (x, y))]
        strict = [t for t in hit if is_heavy_clash(t[1], t[2], t[0])]
        out["in_site"] = {"count": len(hit), "worst": [{"atoms": f"{lab(x)} - {lab(y)}", "distance": round(d, 2)}
                                                       for d, x, y in hit[:top]],
                          "heavy": {"count": len(strict), "worst": [{"atoms": f"{lab(x)} - {lab(y)}", "distance": round(d, 2)}
                                                                      for d, x, y in strict[:top]]}}
    return out


def ligand_identity(a: Side) -> dict:
    if a.ligand is None:
        return {}
    sub = a.st.extract([x.index for x in a.ligand.atom])
    out = {"resname": a.ligand.pdbres.strip(), "n_heavy": len(heavy(a.ligand)),
           "n_h": sum(1 for x in a.ligand.atom if x.atomic_number == 1),
           "formal_charge": sum(x.formal_charge for x in a.ligand.atom),
           "heavy_bonds": sorted("-".join(sorted((f"{b.atom1.resnum}{b.atom1.inscode.strip()}:{b.atom1.pdbname.strip()}",
                                                    f"{b.atom2.resnum}{b.atom2.inscode.strip()}:{b.atom2.pdbname.strip()}")))
                                 for b in sub.bond if b.atom1.atomic_number > 1 and b.atom2.atomic_number > 1)}
    try:
        from rdkit import Chem
        from schrodinger.rdkit import rdkit_adapter

        m = rdkit_adapter.to_rdkit(sub)
        Chem.AssignStereochemistryFrom3D(m)
        out["inchi"] = Chem.MolToInchi(m)
        out["smiles_heavy"] = Chem.MolToSmiles(Chem.RemoveHs(m))
        out["stereocentres"] = [f"{i}:{lab}" for i, lab in Chem.FindMolChiralCenters(m, includeUnassigned=True,
                                                                                    useLegacyImplementation=False)]
    except Exception as exc:  # noqa: BLE001
        out["rdkit_error"] = f"{type(exc).__name__}: {exc}"
    return out


def waters(a: Side, b: Side, match: float, removed: set | None = None, keep: float = 0.0) -> dict:
    """Water oxygens of a and b. Waters of the original that are labelled with a chain removed by the preparation
    (other copies, override) only count when they lie within ``keep`` A of the kept chains (same rule as the cleaning)."""
    kept_xyz = None
    if removed:
        kept_xyz = xyz([x for x in a.st.atom if x.chain in set(a.spec.get("chains") or []) and x.atomic_number > 1])
    oa = []
    for r in a.st.residue:
        if r.pdbres.strip() not in WATER:
            continue
        if kept_xyz is not None and r.chain in removed and min_dist(xyz(r.atom), kept_xyz) > keep:
            continue
        oa += [x for x in r.atom if x.atomic_number == 8]
    ob = [x for r in b.st.residue if r.pdbres.strip() in WATER for x in r.atom if x.atomic_number == 8]
    pa, pb = xyz(oa), xyz(ob)
    d = np.linalg.norm(pa[:, None] - pb[None], axis=2) if len(oa) and len(ob) else np.zeros((len(oa), len(ob)))
    nearest = d.min(axis=1) if len(ob) else np.full(len(oa), np.inf)
    retained = int((nearest <= match).sum())
    new = int(((d.min(axis=0) if len(oa) else np.full(len(ob), np.inf)) > match).sum())
    return {"n_a": len(oa), "n_b": len(ob), "retained": retained, "lost": len(oa) - retained, "new": new,
            "max_shift": round(float(nearest[nearest <= match].max()), 2) if retained else None}


def compare(payload: dict) -> dict:
    plan = payload["plan"]
    a, b = Side(payload["a"], plan), Side(payload["b"], plan)
    keys = sorted(set(a.res) & set(b.res))
    pa, pb, lab = matched_atoms(a, b, keys)
    res = {"a": payload["a"]["path"], "b": payload["b"]["path"], "n_residues_a": len(a.res), "n_residues_b": len(b.res),
           "n_common_residues": len(keys), "residues_only_in_a": [f"{k[0]}{k[1]}" for k in sorted(set(a.res) - set(b.res))],
           "residues_only_in_b": [f"{k[0]}{k[1]}" for k in sorted(set(b.res) - set(a.res))],
           "protein": {"n_atoms": len(pa), "rmsd_in_place": round(rmsd(pa, pb), 3),
                       "rmsd_fitted": round(kabsch_rmsd(pa, pb), 3)}}
    sk = site_keys(a, payload["radius"])
    sa, sb, _ = matched_atoms(a, b, sk)
    res["binding_site"] = {"radius": payload["radius"], "n_residues": len(sk), "n_atoms": len(sa),
                           "residues": [f"{base_name(a.res[k])}{k[0]}{k[1]}" for k in sk],
                           "rmsd_in_place": round(rmsd(sa, sb), 3)}
    if a.ligand is not None and b.ligand is not None:
        lkey = lambda x: (x.resnum, x.inscode.strip(), x.pdbname.strip())  # noqa: E731  (peptide ligands repeat names)
        la = {lkey(x): x for x in heavy(a.ligand)}
        lb = {lkey(x): x for x in heavy(b.ligand)}
        common = sorted(set(la) & set(lb))
        res["ligand"] = {"n_atoms_matched": len(common), "n_heavy_a": len(la), "n_heavy_b": len(lb),
                         "rmsd_in_place": round(rmsd(np.array([la[n].xyz for n in common]),
                                                     np.array([lb[n].xyz for n in common])), 3),
                         "identity_a": ligand_identity(a), "identity_b": ligand_identity(b)}
    da, db = disulfides(a), disulfides(b)
    ssa = {k for p in da for k in p}
    ssb = {k for p in db for k in p}
    states = []
    for k in keys:
        ra, rb = a.res[k], b.res[k]
        if base_name(ra) in ("HIS", "ASP", "GLU", "LYS", "CYS", "TYR"):
            sa_, sb_ = protonation(ra, k in ssa), protonation(rb, k in ssb)
            comparable = sa_ is not None and sb_ is not None      # no hydrogens in the deposited model -> not comparable
            row = {"residue": f"{base_name(ra)}{k[0]}{k[1]}", "a": sa_, "b": sb_, "site": k in sk,
                   "comparable": comparable, "differs": comparable and sa_ != sb_}
            if base_name(ra) == "CYS" and k in ssa:
                for side, r in (("a", ra), ("b", rb)):
                    sg = next((x for x in r.atom if x.pdbname.strip() == "SG"), None)
                    if sg is not None and any(n.atomic_number == 1 for n in sg.bonded_atoms):
                        row[f"note_{side}"] = "hydrogen on a disulfide sulfur (chemically inconsistent)"
            states.append(row)
    res["protonation"] = states
    res["waters"] = waters(a, b, payload["water_match_distance"], set(payload["a"].get("removed_chains", [])),
                           payload["a"].get("keep_distance", 0.0))
    res["disulfides"] = {"a": sorted(f"{x[0]}-{y[0]}" for x, y in da), "b": sorted(f"{x[0]}-{y[0]}" for x, y in db),
                         "identical": da == db}
    res["torsions_over_threshold"] = torsion_differences(a, b, keys, payload["chi_report_deg"])
    res["clashes"] = {"a": clashes(a, payload["clash_overlap"]), "b": clashes(b, payload["clash_overlap"])}
    res["atoms_total"] = {"a": a.st.atom_total, "b": b.st.atom_total}
    return res


if __name__ == "__main__":
    run_main(compare)
