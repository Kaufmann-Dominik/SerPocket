"""Regenerate tests/fixtures/thrombin_1ppb_site.cif from the RCSB entry 1PPB (PDB data: CC0).

Keeps chain H residues with any atom within 10 Å of the covalent inhibitor 0G6 (PPACK) plus the
inhibitor itself and all covalent links between kept residues. The excerpt contains chymotrypsin
numbering with insertion codes (60A–60I), the catalytic triad and two covale struct_conn records.

Usage: python tests/fixtures/make_thrombin_fixture.py path/to/1PPB.cif
"""

import sys
from pathlib import Path

import gemmi

CUTOFF = 10.0


def main(src: str) -> None:
    st = gemmi.read_structure(src)
    st.remove_hydrogens()
    st.remove_alternative_conformations()
    model = st[0]
    lig_atoms = [a for ch in model for r in ch if r.name == "0G6" for a in r]
    ns = gemmi.NeighborSearch(model, st.cell, 5).populate()
    keep: set[tuple[str, str]] = set()
    for a in lig_atoms:
        for m in ns.find_atoms(a.pos, "\0", radius=CUTOFF):
            cra = m.to_cra(model)
            keep.add((cra.chain.name, str(cra.residue.seqid)))
    for ch in model:
        for i in range(len(ch) - 1, -1, -1):
            r = ch[i]
            if (ch.name, str(r.seqid)) not in keep or r.name == "HOH":
                del ch[i]
    st.remove_empty_chains()
    kept = {(c.name, str(r.seqid)) for c in model for r in c}
    conns = [c for c in st.connections
             if (c.partner1.chain_name, str(c.partner1.res_id.seqid)) in kept
             and (c.partner2.chain_name, str(c.partner2.res_id.seqid)) in kept]
    st.connections.clear()
    for c in conns:
        st.connections.append(c)
    # Secondary-structure and assembly records refer to the full entry; Schrödinger 2026-3's mmCIF
    # reader rejects the excerpt with them (pdbx_struct_oper_list), so they are dropped.
    st.helices.clear()
    st.sheets.clear()
    st.assemblies.clear()
    st.setup_entities()
    doc = st.make_mmcif_document()
    doc[0].name = "1PPB_site"
    out = Path(__file__).with_name("thrombin_1ppb_site.cif")
    doc.write_file(str(out))
    print(f"wrote {out}: {sum(len(c) for c in model)} residues, {len(conns)} connections")


if __name__ == "__main__":
    main(sys.argv[1])
