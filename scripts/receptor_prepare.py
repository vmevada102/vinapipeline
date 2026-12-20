#!/usr/bin/env python
"""
Prepare receptors for docking: PDB / mmCIF  ->  clean, protonated  ->  PDBQT  (protein or DNA/RNA).

For every .pdb / .ent / .cif / .mmcif file in the input folder:
  1. keep model 1 and one alternate location per atom
  2. remove water (and, by default, ligands, ions and other HETATM groups; modified residues such as
     MSE are converted to their standard form)
  3. optionally keep only some chains (--chains A,B)
  4. add hydrogens for the chosen pH (Open Babel) and Gasteiger charges
  5. write a rigid-receptor <name>.pdbqt into the receptor folder
Extras:  the removed co-crystal ligands are saved as <output>/../receptor_extras/<name>_ligand_<RES>.pdb
(useful for  scripts/auto_config.py --mode ligand), and the protonated PDB as <name>_H.pdb.

Usage:
    python scripts/receptor_prepare.py -i receptor_input -o receptors
    python scripts/receptor_prepare.py -i receptor_input -o receptors --chains A --ph 7.0 --keep-metals --overwrite
"""
import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import gemmi

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("-i", "--input", default="receptor_input", help="folder (or single file) with PDB/mmCIF files")
ap.add_argument("-o", "--output", default="receptors", help="receptor folder for the .pdbqt files")
ap.add_argument("--chains", help="keep only these chains, e.g. A or A,B (default: all)")
ap.add_argument("--ph", type=float, default=7.4, help="pH used to protonate (default 7.4)")
ap.add_argument("--keep-metals", action="store_true", help="keep metal ions (Zn, Mg, Mn, Fe, Ca, Cu ...) as part of the receptor")
ap.add_argument("--keep-water", action="store_true", help="keep water molecules (not recommended)")
ap.add_argument("--keep-hetero", action="store_true", help="keep all ligands/cofactors as part of the receptor")
ap.add_argument("--overwrite", action="store_true", help="replace existing .pdbqt files")
A = ap.parse_args()

EXT = {".pdb", ".ent", ".cif", ".mmcif"}
METALS = {"ZN", "MG", "MN", "FE", "FE2", "CA", "CU", "CU1", "CO", "NI", "CD"}
WATER = {"HOH", "WAT", "H2O", "DOD"}
MODIFIED = {"MSE": ("MET", {"SE": "SD"}), "SEP": ("SER", {}), "TPO": ("THR", {}), "PTR": ("TYR", {}),
            "CSO": ("CYS", {}), "HYP": ("PRO", {}), "MLY": ("LYS", {}), "M3L": ("LYS", {})}

src = Path(A.input)
files = [src] if src.is_file() else sorted(p for p in src.iterdir() if p.suffix.lower() in EXT) if src.is_dir() else []
if not files:
    sys.exit(f"[ERROR] no PDB/mmCIF files found in {src}")
OUT = Path(A.output)
OUT.mkdir(parents=True, exist_ok=True)
EXTRA = OUT.resolve().parent / "receptor_extras"
OBABEL = "obabel"
chains_wanted = {c.strip() for c in A.chains.split(",")} if A.chains else None


def ligand_structure(res, chain_name):
    """Stand-alone copy of one residue (the residue itself is deleted from the receptor later)."""
    ls = gemmi.Structure()
    ls.add_model(gemmi.Model("1"))
    ls[0].add_chain(gemmi.Chain(chain_name))
    ls[0][chain_name].add_residue(res)  # add_residue copies the residue
    return ls


def clean_structure(path):
    """Return (cleaned gemmi.Structure, removed {resname: count}, ligands [(name, chain, seq, gemmi.Structure)])."""
    st = gemmi.read_structure(str(path))
    if len(st) == 0:
        raise ValueError("no model in file")
    while len(st) > 1:
        del st[1]
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    removed, ligands = {}, []
    model = st[0]
    for ch in list(model):
        if chains_wanted and ch.name not in chains_wanted:
            removed[f"chain {ch.name}"] = len(ch)
            del model[ch.name]
            continue
        keep = []
        for i, res in enumerate(ch):
            name = res.name.strip().upper()
            if name in MODIFIED:
                std, rename = MODIFIED[name]
                res.name = std
                res.het_flag = "A"
                for at in res:
                    if at.name in rename:
                        at.name = rename[at.name]
                        at.element = gemmi.Element(rename[at.name][0])
                keep.append(i)
                continue
            is_water = name in WATER
            info = gemmi.find_tabulated_residue(name)
            is_poly = bool(info) and (info.is_amino_acid() or info.is_nucleic_acid())
            if is_water and not A.keep_water:
                removed[name] = removed.get(name, 0) + 1
            elif is_poly and res.het_flag != "H":
                keep.append(i)
            elif A.keep_hetero or (A.keep_metals and name in METALS):
                keep.append(i)
            elif is_water:
                keep.append(i)
            else:
                removed[name] = removed.get(name, 0) + 1
                if name not in METALS and len(res) >= 6:  # a real ligand, not an ion/small additive
                    ligands.append((name, ch.name, str(res.seqid.num), ligand_structure(res, ch.name)))
        keepset = set(keep)
        for i in reversed(range(len(ch))):  # delete everything that was not kept
            if i not in keepset:
                del ch[i]
    st.remove_empty_chains()
    return st, removed, ligands


def run_obabel(in_pdb, out_pdbqt, out_h_pdb):
    base = [OBABEL, str(in_pdb)]
    r1 = subprocess.run(base + ["-O", str(out_h_pdb), "-h", "-p", str(A.ph)], capture_output=True, text=True, timeout=1800)
    r2 = subprocess.run(base + ["-O", str(out_pdbqt), "-xr", "-h", "-p", str(A.ph), "--partialcharge", "gasteiger"],
                        capture_output=True, text=True, timeout=1800)
    return r1.stderr + r2.stderr


ok = failed = 0
for f in files:
    name = re.sub(r"[^\w.-]", "_", f.stem)
    target = OUT / f"{name}.pdbqt"
    if target.exists() and not A.overwrite:
        print(f"[KEEP] {target.name} exists (use --overwrite to replace)")
        continue
    try:
        st, removed, ligands = clean_structure(f)
        polymers = [ch for ch in st[0] if len(ch)]
        if not polymers:
            raise ValueError("nothing left after cleaning (check --chains)")
        n_res = sum(len(ch) for ch in polymers)
        kinds = {("DNA/RNA" if any(gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_nucleic_acid()
                                  for r in ch) else "protein") for ch in polymers}
        with tempfile.TemporaryDirectory() as td:
            clean = Path(td) / "clean.pdb"
            st.write_pdb(str(clean))
            EXTRA.mkdir(parents=True, exist_ok=True)
            for rn, cn, sn, ls in ligands:  # save removed co-crystal ligands
                ls.write_pdb(str(EXTRA / f"{name}_ligand_{rn}_{cn}{sn}.pdb"))
            msg = run_obabel(clean, target, EXTRA / f"{name}_H.pdb")
        if not target.exists() or target.stat().st_size == 0:
            raise RuntimeError("Open Babel did not write the PDBQT: " + msg.strip()[-300:])
        lines = target.read_text().splitlines()
        atoms = [ln for ln in lines if ln.startswith(("ATOM", "HETATM"))]
        target.write_text(f"REMARK  prepared by receptor_prepare.py from {f.name}, pH {A.ph}\n" +
                          "\n".join(atoms) + "\nEND\n")  # keep only the coordinate lines
        hyd = sum(1 for ln in atoms if ln.split()[-1] == "HD")
        if len(atoms) < 20:
            raise RuntimeError("PDBQT has too few atoms")
        rm = ", ".join(f"{k} x{v}" for k, v in sorted(removed.items())) or "nothing"
        print(f"[OK] {name}: {'/'.join(sorted(kinds))}, {len(polymers)} chain(s) "
              f"({','.join(c.name for c in polymers)}), {n_res} residues, {len(atoms)} atoms in PDBQT "
              f"({hyd} polar H), pH {A.ph}; removed: {rm}")
        if ligands:
            print(f"     co-crystal ligand(s) saved in {EXTRA}: {', '.join(l[0] for l in ligands)} "
                  f"(use with  auto_config.py --mode ligand --ligand <file> --only {name})")
        ok += 1
    except Exception as e:  # noqa: BLE001
        failed += 1
        print(f"[FAIL] {name}: {e}")

print(f"\n{ok} receptor(s) prepared in {OUT}" + (f", {failed} failed" if failed else ""))
if ok == 0:
    sys.exit(1)
