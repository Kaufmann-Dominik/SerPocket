"""Environment probe executed ONLY under ``$SCHRODINGER/run python3`` (Phase 0).

Reads a JSON payload (``--input``) and writes a JSON result (``--output``):

- import status of the configured Schrödinger modules
- release information
- PrepWizardSettings defaults and the ``prepare_structure`` signature
- mmCIF → MAE → MAEGZ → mmCIF round trip on a fixture, checking atom count, auth numbering,
  insertion codes and residue names
- behaviour of insertion-code ASL expressions

Only the standard library and ``schrodinger`` are imported here.
"""

from __future__ import annotations

import argparse
import importlib
import inspect
import json
import sys
import traceback
from pathlib import Path


def _import_status(modules):
    status = {}
    for name in modules:
        try:
            importlib.import_module(name)
            status[name] = {"ok": True}
        except Exception as exc:  # noqa: BLE001 - we want to report any import failure
            status[name] = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
    return status


def _release_info():
    import schrodinger

    info = {"python": sys.version.split()[0]}
    for attr in ("get_release_name", "get_mmshare_version"):
        fn = getattr(schrodinger, attr, None)
        try:
            info[attr] = fn() if fn else None
        except Exception as exc:  # noqa: BLE001
            info[attr] = f"error: {exc}"
    return info


def _prepwizard_info():
    from schrodinger.application import prepwizard

    settings = prepwizard.PrepWizardSettings()
    # PrepWizardSettings is a CompoundParam; toDict() gives the parameter values.
    raw = settings.toDict() if hasattr(settings, "toDict") else {}
    fields = {}
    for key in sorted(raw):
        val = raw[key]
        fields[key] = val if isinstance(val, (str, int, float, bool, type(None), list)) else repr(val)
    return {
        "has_PrepWizardSettings": True,
        "has_prepare_structure": hasattr(prepwizard, "prepare_structure"),
        "prepare_structure_signature": str(inspect.signature(prepwizard.prepare_structure)),
        "settings_defaults": fields,
    }


def _residue_keys(st):
    return [(r.chain, r.resnum, r.inscode.strip(), r.pdbres.strip()) for r in st.residue]


def _round_trip(fixture: str, workdir: str):
    from schrodinger import structure

    work = Path(workdir)
    st0 = structure.StructureReader.read(fixture)
    ref_keys = _residue_keys(st0)
    out = {"fixture": fixture, "atoms_in": st0.atom_total, "residues_in": len(ref_keys), "steps": []}
    def _write_default(st, path):
        st.write(path)

    def _write_mmcif(st, path):
        with structure.MMCIFWriter(path) as writer:
            writer.append(st)

    # Chain: fixture.cif -> .mae -> .maegz -> .cif (MMCIFWriter). "Structure.write('*.cif')" is
    # tested separately: in 2026-3 it writes small-molecule *core* CIF, not mmCIF.
    chain = ((".mae", "Structure.write", _write_default),
             (".maegz", "Structure.write", _write_default),
             (".cif", "structure.MMCIFWriter", _write_mmcif))
    current = fixture
    for ext, writer_name, writer in chain:
        target = str(work / f"roundtrip{ext}")
        writer(structure.StructureReader.read(current), target)
        out["steps"].append(_compare_step(ext, writer_name, target, ref_keys))
        current = target
    out["ok"] = all(s["atoms"] == out["atoms_in"] and s["numbering_and_icodes_identical"] for s in out["steps"])

    core = str(work / "structure_write.cif")
    structure.StructureReader.read(fixture).write(core)
    out["structure_write_cif"] = _compare_step(".cif", "Structure.write", core, ref_keys)
    out["structure_write_cif"]["writes_mmcif"] = "_atom_site.auth_seq_id" in Path(core).read_text()
    return out


def _compare_step(ext, writer_name, path, ref_keys):
    from schrodinger import structure

    st_back = structure.StructureReader.read(path)
    keys = _residue_keys(st_back)
    renamed = sorted({(a[3], b[3]) for a, b in zip(ref_keys, keys) if a[3] != b[3]})
    return {
        "format": ext,
        "writer": writer_name,
        "atoms": st_back.atom_total,
        "residues": len(keys),
        "numbering_and_icodes_identical": [k[:3] for k in keys] == [k[:3] for k in ref_keys],
        "residue_names_identical": not renamed,
        "renamed_residue_names": renamed[:10],
        "icodes_present": sorted({f"{k[1]}{k[2]}" for k in keys if k[2]})[:20],
    }


def _asl_icode_behaviour(fixture: str):
    from schrodinger import structure
    from schrodinger.structutils import analyze

    st = structure.StructureReader.read(fixture)
    probe = {}
    res60 = [r for r in st.residue if r.resnum == 60]
    if not res60:
        return {"skipped": "fixture has no residue 60"}
    chain = res60[0].chain

    def n_res(asl):
        atoms = analyze.evaluate_asl(st, asl)
        return len({(st.atom[i].chain, st.atom[i].resnum, st.atom[i].inscode) for i in atoms})

    probe["res.num 60 (no icode constraint)"] = n_res(f'chain.name "{chain}" and res.num 60')
    probe['res.num 60 and res.inscode "A"'] = n_res(f'chain.name "{chain}" and res.num 60 and res.inscode "A"')
    probe['res.num 57 and res.inscode " "'] = n_res(f'chain.name "{chain}" and res.num 57 and res.inscode " "')
    probe["residues_with_resnum_60"] = len(res60)
    return probe


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args(argv)
    payload = json.loads(Path(args.input).read_text())
    result = {}
    for key, fn in (
        ("imports", lambda: _import_status(payload.get("modules", []))),
        ("release", _release_info),
        ("prepwizard", _prepwizard_info),
        ("round_trip", lambda: _round_trip(payload["fixture"], payload["workdir"])),
        ("asl_icode", lambda: _asl_icode_behaviour(payload["fixture"])),
    ):
        try:
            result[key] = fn()
        except Exception as exc:  # noqa: BLE001 - report every failure, never abort the probe
            result[key] = {"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()[-2000:]}
    Path(args.output).write_text(json.dumps(result, indent=2, default=str))


if __name__ == "__main__":
    main()
