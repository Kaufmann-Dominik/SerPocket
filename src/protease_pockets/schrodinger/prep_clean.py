"""Structure cleaning before prepwizard (runs under ``$SCHRODINGER/run python3``).

Input JSON: ``plan`` (see protease_pockets.prep.plan.build_plan), ``outdir``.
Steps, all driven by the plan and never by typed-in target data:

1. UniProt numbering per residue (mmCIF alignment; also for insertion-coded numbering such as 60A)
2. back-mutation of engineered residues to the UniProt sequence
3. one chain per UniProt mature chain
4. primary ligand, removal of crystallisation adjuvants and distant cofactors
5. per-chain FASTA over the observed range only (Prime fills internal gaps, builds no tails)
6. capping of artificial termini

Writes cleaned.maegz, sequences.fasta, clean_report.txt in ``outdir``.
"""

from __future__ import annotations

import os

import numpy as np

from schrodinger import structure
from schrodinger.protein import captermini
from schrodinger.structutils import build

from .prep_common import (ONE2THREE, THREE2ONE, PrepError, classify, find_ligand, het_residues, heavy,
                          is_polymer, min_dist, polymer_residues, residue_label, run_main, xyz)


def aligned_polymer(st, chains):
    """Polymer residues of ``chains`` that belong to the UniProt alignment (not expression tags / linkers)."""
    return [r for r in polymer_residues(st, chains) if not next(iter(r.atom)).property.get("b_prep_unaligned", False)]


def separate_het_numbers(st, log):
    """Non-polymer residues (waters, hets) whose number equals a polymer residue number in the same chain are moved to
    free numbers: after UniProt renumbering such pairs exist (e.g. water 587 and Lys587) and Prime confuses them."""
    used: dict[str, set[int]] = {}
    top: dict[str, int] = {}
    for r in st.residue:
        top[r.chain] = max(top.get(r.chain, 0), r.resnum)
        if is_polymer(r):
            used.setdefault(r.chain, set()).add(r.resnum)
    moved = 0
    for r in het_residues(st):
        if r.resnum in used.get(r.chain, ()):
            top[r.chain] += 1
            for a in r.atom:
                a.resnum = top[r.chain]
                a.inscode = " "
            moved += 1
    if moved:
        log.append(f"Non-polymer residues renumbered to avoid clashes with UniProt residue numbers: {moved}")


def normalise_chain_names(st, log):
    """prepwizard reads chain ids from FASTA titles (``ID:A``) and only understands single-letter names, so chains
    with longer names (e.g. ``AAA``) are renamed to free single letters. Returns {old: new}."""
    names = sorted({c.name for c in st.chain})
    long_names = [n for n in names if len(n) != 1]
    if not long_names:
        return {}
    pool = [c for c in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789" if c not in names]
    if len(pool) < len(long_names):
        raise PrepError(f"not enough single-letter chain names for {long_names}")
    rename = dict(zip(long_names, pool))
    for a in st.atom:
        if a.chain in rename:
            a.chain = rename[a.chain]
    log.append("Chain names renamed to single letters (prepwizard FASTA parsing): "
               + ", ".join(f"{o}->{n}" for o, n in rename.items()))
    return rename


def delete_chains(st, dropped, kept, plan, log):
    """Delete the polymer chains ``dropped``. Waters and ions/cofactors labelled with a dropped chain stay only within
    ``copy_water_keep_distance`` of the kept chains; ligands and other hets of a dropped chain are removed. Disulfides
    between a dropped and a kept chain are cut and logged (the kept cysteine becomes a free thiol)."""
    sg = [a for r in polymer_residues(st) for a in r.atom if a.pdbname.strip() == "SG"]
    for i, x in enumerate(sg):
        for y in sg[i + 1:]:
            if (x.chain in dropped) != (y.chain in dropped) and np.linalg.norm(np.array(x.xyz) - np.array(y.xyz)) < 2.3:
                kept_a, gone_a = (y, x) if x.chain in dropped else (x, y)
                log.append(f"  disulfide cut: Cys{kept_a.resnum}{kept_a.chain} loses its partner "
                           f"Cys{gone_a.resnum}{gone_a.chain} (removed); prepared as a free thiol")
    keep_xyz = xyz([a for a in st.atom if a.chain in kept and a.atomic_number > 1])
    dist = plan["cleaning"]["copy_water_keep_distance"]
    kill, nwat_k, nwat_r, nhet_k, nhet_r = [], 0, 0, 0, 0
    for r in st.residue:
        if r.chain not in dropped:
            continue
        if is_polymer(r):
            kill += [a.index for a in r.atom]
            continue
        water = r.pdbres.strip() in plan["het_groups"]["water"]
        kind = classify(plan["het_groups"], r.pdbres)
        near = (water or kind == "cofactor") and min_dist(xyz(r.atom), keep_xyz) <= dist
        if near:
            nwat_k += water
            nhet_k += not water
        else:
            kill += [a.index for a in r.atom]
            nwat_r += water
            nhet_r += not water
    st.deleteAtoms(kill)
    log.append(f"  labelled with removed chains: {nwat_k} waters and {nhet_k} ions/cofactors kept (within {dist} A of "
               f"the kept unit), {nwat_r} waters and {nhet_r} hets (incl. ligands of removed copies) removed")


def select_copy(st, copies, plan, log):
    """Keep one copy of the protease: the approved chain plus, for every other chain family (e.g. the three chains of
    chymotrypsin), the member closest to the kept unit. Other copies are removed. Waters/ions/hets labelled with a
    removed chain survive only if they are waters or ions/cofactors within ``copy_water_keep_distance`` of the kept
    unit; ligands and other hets of a removed copy are removed."""
    sel, families = copies["selected_chain"], copies["families"]
    present = {c.name for c in st.chain}
    if sel not in present:
        raise PrepError(f"approved chain {sel} not found in the structure (chains {sorted(present)})")

    def prot_xyz(chains):
        return xyz([a for r in polymer_residues(st, set(chains)) for a in heavy(r)])

    kept = {sel}
    todo = [f for f in families if sel not in f]
    dropped: set[str] = {c for f in families if sel in f for c in f if c != sel}
    while todo:
        ref = prot_xyz(kept)
        best = None
        for f in todo:
            for c in f:
                d = min_dist(prot_xyz({c}), ref)
                if best is None or d < best[0]:
                    best = (d, f, c)
        d, fam, chosen = best
        kept.add(chosen)
        dropped |= set(fam) - {chosen}
        todo.remove(fam)
        log.append(f"  family {'/'.join(fam)}: chain {chosen} is the copy in contact with the kept unit "
                   f"(closest approach {d:.1f} A)")
    delete_chains(st, dropped, kept, plan, log)
    log.append(f"Copies: the entry holds several copies of the protease; approved chain {sel}; kept chains "
               f"{', '.join(sorted(kept))}; removed copy chains {', '.join(sorted(dropped))}")
    return kept


def to_uniprot_numbering(st, residue_map, chains, log):
    """Renumber every aligned residue to its UniProt position (insertion codes are removed).

    ``residue_map`` rows: chain, auth number, insertion code, UniProt number (from the mmCIF alignment). Residues
    outside the alignment (tags, linkers) keep their author number; a clash with a UniProt number is an error.
    """
    new = {(m["chain"], m["auth"], m["icode"]): m["uniprot"] for m in residue_map}
    todo, unmapped = [], []
    for r in polymer_residues(st, set(chains)):
        key = (r.chain, r.resnum, r.inscode.strip())
        if key in new:
            todo.append((r, new[key]))
        else:
            unmapped.append(r)
    taken = {(r.chain, u) for r, u in todo}
    clash = [residue_label(r) for r in unmapped if (r.chain, r.resnum) in taken]
    if clash:
        raise PrepError(f"residues outside the UniProt alignment would collide with UniProt numbers: {clash}")
    changed = inserted = 0
    for r in unmapped:                       # non-native residues: marked, excluded from checks and FASTA
        for a in r.atom:
            a.property["b_prep_unaligned"] = True
    for r, u in todo:
        if r.resnum != u or r.inscode.strip():
            changed += 1
            inserted += bool(r.inscode.strip())
        for a in r.atom:
            a.resnum = u
            a.inscode = " "
    log.append(f"UniProt numbering: {len(todo)} residues mapped per residue, {changed} renumbered "
               f"({inserted} with insertion codes), {len(unmapped)} outside the alignment kept as is"
               + (f" ({', '.join(residue_label(r) for r in unmapped[:8])}{'...' if len(unmapped) > 8 else ''})"
                  if unmapped else ""))


def find_mismatches(st, uni_seq, chains, log):
    out = []
    for r in aligned_polymer(st, set(chains)):
        if not 1 <= r.resnum <= len(uni_seq):
            continue
        obs = THREE2ONE.get(r.pdbres.strip())
        if obs and obs != uni_seq[r.resnum - 1]:
            out.append((r.chain, r.resnum, r.inscode, r.pdbres.strip(), ONE2THREE[uni_seq[r.resnum - 1]]))
    log.append(f"Engineered mutations / differences vs. UniProt: {len(out)}")
    return out


def mutate_back(st, mismatches, log):
    for chain, resnum, ins, old, new in mismatches:
        res = next(r for r in st.residue if r.chain == chain and r.resnum == resnum and r.inscode == ins)
        build.mutate(st, next(iter(res.atom)).index, new)
        log.append(f"  mutated {old}{resnum}{chain} -> {new}  (CHECK clashes/orientation visually)")


def split_chains(st, mature, chains, log):
    """Give every UniProt mature chain its own chain letter; returns the set of chains holding the protein."""
    orig = sorted(set(chains))
    if len(mature) < 2:
        log.append("Chain split: UniProt lists at most one mature chain, nothing split")
        return set(chains)
    if len(orig) >= len(mature):
        log.append(f"Chain split: the entry already has {len(orig)} chains ({', '.join(orig)}) for "
                   f"{len(mature)} mature chains, nothing split")
        return set(chains)
    if len(orig) != 1:
        raise PrepError(f"mature-chain split with several source chains {orig} is not supported")
    used = {c.name for c in st.chain}
    protein = set(orig)
    for i, f in enumerate(mature):
        if i == 0:
            log.append(f"Chain split: residues {f['start']}-{f['end']} ({f['description']}) stay in chain {orig[0]}")
            continue
        letter = next(c for c in "ABCDEFGHIJKLMNOPQRSTUVWXYZ" if c not in used)
        used.add(letter)
        protein.add(letter)
        n = 0
        for r in polymer_residues(st, set(orig)):
            if f["start"] <= r.resnum <= f["end"]:
                for a in r.atom:
                    a.chain = letter
                n += 1
        log.append(f"Chain split: residues {f['start']}-{f['end']} ({f['description']}) -> chain {letter} "
                   f"({n} residues)")
    return protein


def remove_hets(st, ligand, plan, log):
    het, cl, ov = plan["het_groups"], plan["cleaning"], plan["overrides"]
    keep, drop = set(ov.get("keep_hets", [])), set(ov.get("remove_hets", []))
    lig_xyz = xyz(heavy(ligand)) if ligand is not None else None
    kill, kept = [], []
    for r in het_residues(st):
        name, kind = r.pdbres.strip(), classify(het, r.pdbres)
        if ligand is not None and r.chain == ligand.chain and r.resnum == ligand.resnum \
                and r.inscode == ligand.inscode and name == ligand.pdbres.strip():
            continue
        if name in keep:
            kept.append(f"{name}{r.resnum}")
            log.append(f"  kept {name} {r.chain}{r.resnum} (override keep_hets)")
        elif name in drop:
            kill += [a.index for a in r.atom]
            log.append(f"  removed {name} {r.chain}{r.resnum} (override remove_hets)")
        elif kind == "adjuvant" and cl["remove_adjuvants"]:
            kill += [a.index for a in r.atom]
            log.append(f"  removed crystallisation adjuvant {name} {r.chain}{r.resnum}")
        elif kind == "cofactor":
            if lig_xyz is None or min_dist(xyz(r.atom), lig_xyz) <= cl["cofactor_radius"]:
                kept.append(f"{name}{r.resnum}")
            else:
                kill += [a.index for a in r.atom]
                log.append(f"  removed cofactor/ion {name} {r.chain}{r.resnum} (> {cl['cofactor_radius']} A from ligand)")
        elif kind == "glycan":
            if cl["remove_glycans"]:
                kill += [a.index for a in r.atom]
                log.append(f"  removed glycan {name} {r.chain}{r.resnum} (cleaning.remove_glycans)")
            else:
                kept.append(f"{name}{r.resnum}")
                log.append(f"  kept glycan {name} {r.chain}{r.resnum} (cleaning.remove_glycans is off)")
        elif kind == "unknown":
            log.append(f"  UNKNOWN het group {name} {r.chain}{r.resnum} kept - decide manually")
    st.deleteAtoms(kill)
    log.append(f"Kept cofactors/ions within {cl['cofactor_radius']} A of ligand: {', '.join(kept) or 'none'}")


def chain_ranges(st, chains):
    out = {}
    for r in aligned_polymer(st, chains):
        lo, hi = out.get(r.chain, (10**9, -10**9))
        out[r.chain] = (min(lo, r.resnum), max(hi, r.resnum))
    return out


def write_fasta(st, uni_seq, pdb_id, chains, path):
    rng = chain_ranges(st, chains)
    with open(path, "w") as fh:
        for ch, (lo, hi) in sorted(rng.items()):
            fh.write(f">{pdb_id}:{ch}\n{uni_seq[lo - 1:hi]}\n")
    return rng


def cap_chain_ends(st, mature, construct, ligand, plan, chains, log):
    """Cap an end only when it is artificial: the neighbouring residue of the same mature chain lies inside the
    construct but is unobserved, and the terminal residue is not within ``cap_min_ligand_distance`` of the ligand."""
    cl = plan["cleaning"]
    rng = chain_ranges(st, chains)
    lig_xyz = xyz(heavy(ligand)) if ligand is not None else None
    ends = {}
    for ch, (lo, hi) in sorted(rng.items()):
        f = next((m for m in mature if m["start"] <= lo <= m["end"]), {"start": construct[0], "end": construct[1]})
        lo_b, hi_b = max(f["start"], construct[0]), min(f["end"], construct[1])
        flags = []
        for side, no, missing in (("N", lo, lo > lo_b), ("C", hi, hi < hi_b)):
            res = next(r for r in aligned_polymer(st, {ch}) if r.resnum == no)
            near = lig_xyz is not None and min_dist(xyz(res.atom), lig_xyz) < cl["cap_min_ligand_distance"]
            if missing and near:
                log.append(f"  NOT capped: {side}-terminus {residue_label(res)} is < "
                           f"{cl['cap_min_ligand_distance']} A from ligand (check manually)")
            elif missing and not cl["cap_termini"]:
                log.append(f"  NOT capped: {side}-terminus {residue_label(res)} (capping disabled)")
            elif missing:
                log.append(f"  capping {side}-terminus of chain {ch} at {residue_label(res)} "
                           f"({'ACE' if side == 'N' else 'NMA'})")
            else:
                log.append(f"  free {side}-terminus of chain {ch} at {residue_label(res)} "
                           "(real terminus / cleavage site)")
            flags.append(bool(missing and not near and cl["cap_termini"]))
        ends[ch] = tuple(flags)
    for ch, (n, c) in sorted(ends.items()):
        if not (n or c):
            continue
        idx = [a.index for r in polymer_residues(st, {ch}) for a in r.atom]
        sub = st.extract(idx)
        sub = captermini.CapTermini(sub, frag_min_atoms=0, cap_n_terminus=n, cap_c_terminus=c).outputStructure()
        keep = sorted({a.index for a in st.atom} - set(idx))
        new = sub.copy()
        new.extend(st.extract(keep))
        for k, v in st.property.items():
            new.property[k] = v
        st = new
    return st, ends


def clean(payload: dict) -> dict:
    plan, outdir = payload["plan"], payload["outdir"]
    cl = plan["cleaning"]
    os.makedirs(outdir, exist_ok=True)
    st = next(structure.StructureReader(plan["cif"]))
    log = [f"Structure {plan['pdb_id']}, UniProt {plan['accession']}, {st.atom_total} atoms"]
    chains = set(plan["target_chains"])
    missing = chains - {c.name for c in st.chain}
    if missing:
        raise PrepError(f"chains {sorted(missing)} from the mmCIF alignment not found in the structure")
    if plan["ligand"] and plan["ligand"].endswith(":polypeptide"):
        chains -= {plan["ligand"].split(":")[0]}       # a peptide ligand chain is not part of the protease
    uni_seq = plan["uniprot_sequence"]
    construct = tuple(plan["construct"])
    if plan.get("copies"):
        chains = select_copy(st, plan["copies"], plan, log)
    rm = set(plan["overrides"].get("remove_chains", []))
    if rm:
        unknown = rm - {c.name for c in st.chain}
        if unknown:
            raise PrepError(f"overrides.remove_chains: chains {sorted(unknown)} not in the structure")
        if rm >= chains:
            raise PrepError("overrides.remove_chains would remove every protein chain")
        delete_chains(st, rm, chains - rm, plan, log)
        log.append(f"Chains removed by override (justification in the target config): {', '.join(sorted(rm))}")
        chains = chains - rm
    source_chains = sorted(chains)
    removed_chains = sorted((set(plan["target_chains"]) - set(chains)) | rm)
    extra = sorted({r.chain for r in polymer_residues(st) if r.chain not in chains})
    pl = plan["ligand"].split(":")[0] if plan["ligand"] and plan["ligand"].endswith(":polypeptide") else None
    extra = [c for c in extra if c != pl]
    if extra:
        log.append("NOTE: polymer chains that are not part of the protease and are kept (decide whether they matter): "
                   + ", ".join(f"{c} ({len(polymer_residues(st, {c}))} residues)" for c in extra))

    if cl["to_uniprot_numbering"]:
        to_uniprot_numbering(st, plan["residue_map"], chains, log)
    separate_het_numbers(st, log)
    rename = normalise_chain_names(st, log)
    if rename:
        chains = {rename.get(c, c) for c in chains}
        if plan["ligand"] and plan["ligand"].endswith(":polypeptide"):
            lc = plan["ligand"].split(":")[0]
            plan = dict(plan, ligand=f"{rename.get(lc, lc)}:polypeptide")
    if cl["back_mutate_to_uniprot"]:
        mutate_back(st, find_mismatches(st, uni_seq, chains, log), log)
    mature = plan["mature_chains"]
    if rm:   # UniProt chains without any residue left (removed by override) take no part in splitting/capping
        have = {r.resnum for r in aligned_polymer(st, chains)}
        mature = [m for m in mature if any(m["start"] <= n <= m["end"] for n in have)]
    if cl["split_mature_chains"]:
        chains = split_chains(st, mature, chains, log)

    ligand, n_copies = find_ligand(st, plan["het_groups"], plan["ligand"])
    if plan["ligand"] and ligand is None:
        raise PrepError(f"primary ligand {plan['ligand']} not found in the structure")
    lig_label = residue_label(ligand) if ligand is not None else None
    log.append(f"Ligand: {lig_label or 'none found'} (source: {plan['ligand_source']}"
               + (f"; {n_copies} copies, the largest is used" if n_copies > 1 else "") + ")")
    remove_hets(st, ligand, plan, log)

    fasta = os.path.join(outdir, "sequences.fasta")
    ranges = write_fasta(st, uni_seq, plan["pdb_id"], chains, fasta)
    log.append("FASTA (observed range per chain, no tails, nothing between chains): "
               + ", ".join(f"{c}:{lo}-{hi}" for c, (lo, hi) in sorted(ranges.items())))
    log.append("Termini:")
    st, caps = cap_chain_ends(st, mature, construct, ligand, plan, chains, log)
    out = os.path.join(outdir, "cleaned.maegz")
    st.write(out)
    report = os.path.join(outdir, "clean_report.txt")
    with open(report, "w") as fh:
        fh.write("\n".join(log) + "\n")
    return {"cleaned": out, "fasta": fasta, "report": report, "log": log, "protein_chains": sorted(chains),
            "source_chains": source_chains, "removed_source_chains": removed_chains, "chain_renames": rename,
            "ligand": lig_label, "ligand_resname": ligand.pdbres.strip() if ligand is not None else None,
            "fasta_ranges": {c: list(v) for c, v in ranges.items()},
            "caps": {c: {"N": v[0], "C": v[1]} for c, v in caps.items()}, "atoms": st.atom_total}


if __name__ == "__main__":
    run_main(clean)
