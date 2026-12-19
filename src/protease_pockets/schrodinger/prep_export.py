"""Derivative files of a prepared complex (Spec 3.2); runs under ``$SCHRODINGER/run python3``.

The prepared MAEGZ stays authoritative and is never rewritten. From it this module writes

* ``<prefix>_receptor.maegz``       protein + waters + ions/cofactors, without the ligand,
* ``<prefix>_ligand_prepared.{sdf,mae}``  the ligand with its prepared pose,
* ``<prefix>_ligand_original.sdf``  the ligand with the deposited pose (from the untouched source mmCIF),
* ``atoms_{complex,receptor,ligand}.json``  residue-contiguous atom tables (the project side writes PDB/mmCIF from them,
  because the Schrödinger mmCIF writer loses the residue of hydrogens that are not stored next to their residue),
* ``atom_map.tsv``  every atom of the derivative files -> source mmCIF atom (see ``map_source``).

A covalent bond between ligand and protein is cut **only in the derivative files**; the open valence is capped with a
hydrogen (decision D32). Covalent bonds are found from the bond table, not from a residue name.

Input JSON: ``prepared``, ``original`` (mmCIF), ``plan``, ``clean`` (clean.json), ``outdir``, ``prefix``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from schrodinger import structure
from schrodinger.structutils import build

from .prep_common import WATER, find_ligand, heavy, is_polymer, ligand_chain, run_main

METALS = {"LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA", "ZN", "MN", "FE", "CO", "NI", "CU", "CD", "HG", "AL"}
CAPS = {"ACE", "NMA", "NME"}
WATER_MATCH = 2.0    # A: waters may move during refinement (partial-occupancy waters up to ~1.6 A seen)
HET_MATCH = 1.5      # A: ligands, ions and cofactors


def _blank(s: str) -> str:
    return (s or "").strip()


def covalent_bonds(st, lig_idx: set[int]) -> list[tuple[int, int]]:
    """(ligand atom, other atom) pairs bonded across the ligand boundary; metals and waters are not covalent contacts."""
    out = []
    for b in st.bond:
        i, j = b.atom1.index, b.atom2.index
        if (i in lig_idx) == (j in lig_idx):
            continue
        a, o = (i, j) if i in lig_idx else (j, i)
        if st.atom[a].element.upper() in METALS or st.atom[o].element.upper() in METALS:
            continue
        if st.atom[o].pdbres.strip() in WATER:
            continue
        out.append((a, o))
    return out


def cap(sub, idx: int, parent) -> int:
    """Add hydrogens to atom ``idx`` of ``sub`` and label them like their parent atom's residue."""
    n0 = sub.atom_total
    build.add_hydrogens(sub, atom_list=[idx])
    for k, a in enumerate(sub.atom[n0 + 1:], 1):
        a.pdbres, a.chain, a.resnum, a.inscode = parent.pdbres, parent.chain, parent.resnum, parent.inscode
        a.pdbname = f" HX{k}"
    return sub.atom_total - n0


def uncap(sub, idx: int) -> str:
    """Leave a cut ligand atom uncapped; a negative formal charge (borate) is raised by one. Returns a log text."""
    a = sub.atom[idx]
    before = a.formal_charge
    if before < 0:
        a.formal_charge = before + 1
    return f"{a.element}{a.pdbname.strip()} left uncapped, formal charge {before:+d} -> {a.formal_charge:+d}"


def extract(st, idxs: set[int]):
    """Sub-structure plus the map new index -> complex index (extract keeps the original atom order)."""
    order = sorted(idxs)
    return st.extract(order, copy_props=True), {k + 1: i for k, i in enumerate(order)}


def table(st, back: dict[int, int], roles: dict[int, str], cap_role: str = "protein") -> list[dict]:
    """Residue-contiguous atom table: chains in order of first appearance, residues in structure order."""
    rows, seen = [], {}
    for r in st.residue:
        for a in r.atom:
            ch = _blank(a.chain)
            seen.setdefault(ch, len(seen))
            sidx = back.get(a.index)
            tf = getattr(a, "temperature_factor", None)
            rows.append({"chain": ch, "resnum": a.resnum, "icode": _blank(a.inscode), "resname": a.pdbres.strip(),
                         "name": a.pdbname.strip(), "element": a.element, "x": round(a.x, 4), "y": round(a.y, 4),
                         "z": round(a.z, 4), "charge": a.formal_charge, "bfactor": float(tf) if tf else 0.0,
                         "role": cap_role if sidx is None else roles[sidx], "sidx": sidx,
                         "_rank": seen[ch]})
    rows.sort(key=lambda d: d["_rank"])                       # stable: residue/atom order kept inside a chain
    for d in rows:
        d.pop("_rank")
    return rows


# --------------------------------------------------------------------------- mapping to the source mmCIF
class Source:
    """The untouched source mmCIF as seen by Schrödinger, indexed for the atom mapping."""

    def __init__(self, path: str, plan: dict, clean: dict):
        self.st = next(structure.StructureReader(path))
        self.plan, self.clean = plan, clean
        self.atoms: dict[tuple, dict] = {}
        for r in self.st.residue:
            for a in r.atom:
                self.atoms.setdefault((r.chain, r.resnum, _blank(r.inscode)), {}).setdefault(a.pdbname.strip(), a)
        self.resname = {(r.chain, r.resnum, _blank(r.inscode)): r.pdbres.strip() for r in self.st.residue}
        removed = set(clean.get("removed_source_chains", []))
        self.rev: dict[int, list[tuple]] = {}
        for m in plan["residue_map"]:
            if m["chain"] not in removed:
                self.rev.setdefault(m["uniprot"], []).append((m["chain"], m["auth"], m["icode"]))
        self.uniprot = {(m["chain"], m["auth"], m["icode"]): m["uniprot"] for m in plan["residue_map"]}
        self.inv_rename = {v: k for k, v in clean.get("chain_renames", {}).items()}
        self.used: set[tuple] = set()

    def polymer_source(self, chain: str, num: int, icode: str):
        """Source residue key of a prepared protein residue (UniProt number + chain); None if not resolvable."""
        schain = self.inv_rename.get(chain, chain)
        cands = self.rev.get(num, [])
        pick = [c for c in cands if c[0] == schain] or (cands if len(cands) == 1 else [])
        if len(pick) == 1:
            return pick[0]
        direct = (schain, num, icode)                          # outside the UniProt alignment: author number kept
        return direct if direct in self.atoms and direct not in self.uniprot else None

    def hets(self, resname: str) -> list[tuple]:
        return [(k, n, a) for k, d in self.atoms.items() if self.resname[k] == resname for n, a in d.items()
                if a.atomic_number > 1]


def map_source(rows: list[dict], src: Source, ligand_name: str | None, ligand_key) -> dict:
    """Fill ``origin``/``src_*`` of every row; returns counters."""
    stats = {"source": 0, "added_hydrogen": 0, "built_by_prime": 0, "cap": 0, "added_oxt": 0, "export_cap": 0,
             "unmapped_heavy": 0, "unmapped_heavy_atoms": []}
    het_cache: dict[str, list] = {}
    taken: set[tuple] = set()
    # polymer atoms first, then hetero atoms by coordinates (greedy nearest, one-to-one)
    for r in rows:
        r.update(origin=None, src_chain=None, src_auth_seq_id=None, src_icode=None, src_resname=None, src_atom=None,
                 uniprot=None, match=None)
        if r["role"] != "protein":
            continue
        key = src.polymer_source(r["chain"], r["resnum"], r["icode"])
        if r["resname"] in CAPS and key is None:
            r["origin"] = "cap"
            continue
        if key is None:
            r["origin"] = "built_by_prime"                    # whole residue absent from the source
            continue
        r.update(src_chain=key[0], src_auth_seq_id=key[1], src_icode=key[2], src_resname=src.resname[key],
                 uniprot=src.uniprot.get(key))
        names = src.atoms[key]
        if r["name"] in names:
            r.update(origin="source", src_atom=r["name"], match="name")
        elif r["element"] == "H":
            r["origin"] = "added_hydrogen"
        elif r["name"] == "OXT":
            r["origin"] = "added_oxt"
        else:
            r["origin"] = "built_by_prime"
    for role in ("water", "het", "ligand"):
        group = [r for r in rows if r["role"] == role]
        for resname in sorted({r["resname"] for r in group}):
            mine = [r for r in group if r["resname"] == resname and r["element"] != "H"]
            cand = het_cache.setdefault(resname, src.hets(resname))
            pairs = []
            for i, r in enumerate(mine):
                for j, (k, n, a) in enumerate(cand):
                    if a.element != r["element"]:
                        continue
                    if role == "ligand" and ligand_key is not None and (k != ligand_key or n != r["name"]):
                        continue
                    d = float(np.linalg.norm(np.array([r["x"], r["y"], r["z"]]) - np.array(a.xyz)))
                    if d <= (WATER_MATCH if role == "water" else HET_MATCH):
                        pairs.append((d, i, j))
            used_i, used_j = set(), set()
            for d, i, j in sorted(pairs):
                if i in used_i or j in used_j:
                    continue
                used_i.add(i)
                used_j.add(j)
                k, n, _ = cand[j]
                mine[i].update(origin="source", src_chain=k[0], src_auth_seq_id=k[1], src_icode=k[2],
                               src_resname=resname, src_atom=n, uniprot=None, match=f"coordinates ({d:.2f} A)")
    for r in rows:
        if r["origin"] is None:
            if r["element"] == "H":
                r["origin"] = "added_hydrogen"
            elif r["name"] == "OXT":
                r["origin"] = "added_oxt"                      # terminal oxygen added by prepwizard (-addOXT)
            else:
                r["origin"] = "unmapped"
                stats["unmapped_heavy"] += 1
                stats["unmapped_heavy_atoms"].append(f"{r['resname']}{r['resnum']}{r['icode']}{r['chain']}:{r['name']}")
        stats[r["origin"]] = stats.get(r["origin"], 0) + 1
    return stats


COLUMNS = ["complex_idx", "receptor_idx", "ligand_prepared_idx", "chain", "resnum", "icode", "resname", "atom", "element",
           "role", "origin", "match", "src_chain", "src_auth_seq_id", "src_icode", "src_resname", "src_atom", "uniprot"]


def write_map(path: Path, comp: list[dict], rec: list[dict], lig: list[dict]) -> int:
    """One row per atom of the union of the three tables; ``*_idx`` is the 1-based position in the exported file."""
    by_sidx = {}
    for name, rows in (("complex_idx", comp), ("receptor_idx", rec), ("ligand_prepared_idx", lig)):
        for k, r in enumerate(rows, 1):
            key = r["sidx"] if r["sidx"] is not None else (name, k)
            by_sidx.setdefault(key, {"row": r})[name] = k
    out = []
    for e in by_sidx.values():
        r = e["row"]
        out.append([e.get("complex_idx", ""), e.get("receptor_idx", ""), e.get("ligand_prepared_idx", ""), r["chain"],
                    r["resnum"], r["icode"], r["resname"], r["name"], r["element"], r["role"], r["origin"], r["match"] or "",
                    *(("" if r[k] is None else r[k]) for k in ("src_chain", "src_auth_seq_id", "src_icode", "src_resname",
                                                                 "src_atom", "uniprot"))])
    out.sort(key=lambda x: (x[0] == "", x[0] or 0, x[1] == "", x[1] or 0, x[2] or 0))
    with open(path, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        fh.writelines("\t".join(str(v) for v in row) + "\n" for row in out)
    return len(out)


# --------------------------------------------------------------------------- main
def export(payload: dict) -> dict:
    plan, clean = payload["plan"], payload["clean"]
    out, prefix = Path(payload["outdir"]), payload["prefix"]
    out.mkdir(parents=True, exist_ok=True)
    st = next(structure.StructureReader(payload["prepared"]))
    ligand, _ = find_ligand(st, plan["het_groups"], plan.get("ligand"))
    if ligand is None:
        raise RuntimeError("no ligand found in the prepared complex")
    lig_idx = {a.index for a in ligand.atom}
    rest_idx = set(range(1, st.atom_total + 1)) - lig_idx
    roles = {}
    for r in st.residue:
        kind = "water" if r.pdbres.strip() in WATER else ("protein" if is_polymer(r) else "het")
        for a in r.atom:
            roles[a.index] = "ligand" if a.index in lig_idx else kind
    cov = covalent_bonds(st, lig_idx)
    info: dict = {"ligand": {"resname": ligand.pdbres.strip(), "n_atoms": len(lig_idx),
                             "peptide": bool(ligand_chain(ligand))},
                  "covalent_bonds_cut": [], "deviations": []}

    rec, rmap = extract(st, rest_idx)
    lig, lmap = extract(st, lig_idx)
    rinv = {v: k for k, v in rmap.items()}
    linv = {v: k for k, v in lmap.items()}
    charge_before = sum(a.formal_charge for a in lig.atom)
    no_cap = {e.upper() for e in payload.get("uncapped_ligand_elements", [])}
    for a_idx, o_idx in cov:
        la, ro = st.atom[a_idx], st.atom[o_idx]
        nr = cap(rec, rinv[o_idx], ro)
        if la.element.upper() in no_cap:
            nl, note = 0, uncap(lig, linv[a_idx])
        else:
            nl, note = cap(lig, linv[a_idx], la), "open valence capped with hydrogen"
        desc = (f"{la.pdbres.strip()}{la.resnum}{_blank(la.chain)}:{la.pdbname.strip()} - "
                f"{ro.pdbres.strip()}{ro.resnum}{_blank(ro.inscode)}{_blank(ro.chain)}:{ro.pdbname.strip()}")
        info["covalent_bonds_cut"].append({"bond": desc, "H_added_to_receptor": nr, "H_added_to_ligand": nl,
                                           "ligand_side": note})
        info["deviations"].append(f"covalent bond {desc} cut in the receptor and ligand exports only (D32, D36): receptor "
                                  f"side capped with hydrogen, ligand side {note}; the complex files keep the bond")
    info["ligand"]["formal_charge_prepared"] = sum(a.formal_charge for a in lig.atom)
    info["ligand"]["formal_charge_before_cut"] = charge_before

    files = {}
    p = out / f"{prefix}_receptor.maegz"
    rec.write(str(p))
    files["receptor_maegz"] = p.name
    p = out / f"{prefix}_ligand_prepared.mae"
    lig.write(str(p))
    files["ligand_prepared_mae"] = p.name
    p = out / f"{prefix}_ligand_prepared.sdf"
    lig.write(str(p))
    files["ligand_prepared_sdf"] = p.name

    # ligand with the deposited pose, from the untouched source
    src = Source(payload["original"], plan, clean)
    chains = {plan["approved_chain"]} if plan.get("copies") else None
    olig, _ = find_ligand(src.st, plan["het_groups"], plan.get("ligand"), chains=chains)
    ligand_key = None
    if olig is None:
        info["deviations"].append("ligand of the source mmCIF not found; ligand_original.sdf not written")
    else:
        oidx = {a.index for a in olig.atom}
        ligand_key = None if ligand_chain(olig) else (olig.chain, olig.resnum, _blank(olig.inscode))
        osub, ob = extract(src.st, oidx)
        oinv = {v: k for k, v in ob.items()}
        for a_idx, o_idx in covalent_bonds(src.st, oidx):
            if src.st.atom[a_idx].element.upper() in no_cap:
                uncap(osub, oinv[a_idx])
            else:
                cap(osub, oinv[a_idx], src.st.atom[a_idx])
        p = out / f"{prefix}_ligand_original.sdf"
        osub.write(str(p))
        files["ligand_original_sdf"] = p.name
        info["ligand"]["n_heavy_original"] = len(heavy(olig))
    info["ligand"]["n_heavy_prepared"] = len([a for a in lig.atom if a.atomic_number > 1])

    comp_t = table(st, {i: i for i in range(1, st.atom_total + 1)}, roles)
    rec_t = table(rec, rmap, roles, "protein")
    lig_t = table(lig, lmap, roles, "ligand")
    # the source mapping describes atoms of the complex; the other tables share the same atoms (by sidx)
    stats = map_source(comp_t, src, ligand.pdbres.strip() if not ligand_chain(ligand) else None, ligand_key)
    by_sidx = {r["sidx"]: r for r in comp_t}
    for t in (rec_t, lig_t):
        for r in t:
            c = by_sidx.get(r["sidx"])
            if c is not None:
                r.update({k: c[k] for k in ("origin", "src_chain", "src_auth_seq_id", "src_icode", "src_resname",
                                              "src_atom", "uniprot", "match")})
            else:
                r.update(origin="export_cap", src_chain=None, src_auth_seq_id=None, src_icode=None, src_resname=None,
                         src_atom=None, uniprot=None, match=None)
    import json

    for name, t in (("complex", comp_t), ("receptor", rec_t), ("ligand", lig_t)):
        with open(out / f"atoms_{name}.json", "w") as fh:
            json.dump(t, fh)
        files[f"atoms_{name}_json"] = f"atoms_{name}.json"
    n_map = write_map(out / "atom_map.tsv", comp_t, rec_t, lig_t)
    files["atom_map_tsv"] = "atom_map.tsv"
    stats["unmapped_heavy_atoms"] = stats["unmapped_heavy_atoms"][:20]
    info.update(files=files, atom_map={"rows": n_map, **stats},
                counts={"complex": len(comp_t), "receptor": len(rec_t), "ligand_prepared": len(lig_t)})
    return info


if __name__ == "__main__":
    run_main(export)
