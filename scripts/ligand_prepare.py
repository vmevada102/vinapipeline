#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Ligand preparation: SDF / multi-SDF / MOL / MOL2 / PDB / SMILES (.smi .smiles .txt .csv)
-> docking-ready PDBQT files (RDKit conformers + MMFF94/UFF minimisation + Meeko).

Usage
-----
    python scripts/ligand_prepare.py                   # reads ./input, writes ./ligands (asks to confirm)
    python scripts/ligand_prepare.py -i input -o ligands --yes --conformers 10 --jobs 4

SMILES files: one molecule per line, "SMILES[,|space|tab]NAME". Lines starting with # are ignored.
Output: <out>/<name>.pdbqt, ligand_properties.csv, error_log.txt, error_convert.txt
Requires the vina_pipeline conda environment (rdkit, meeko, pandas).
"""
import argparse
import os
import re
import sys
import traceback
from multiprocessing import Pool, cpu_count

try:
    import pandas as pd
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem, Descriptors, Lipinski
except ImportError as e:  # pragma: no cover
    sys.exit(f"[ERROR] {e}\nActivate the environment first:  conda activate vina_pipeline")

RDLogger.DisableLog("rdApp.*")

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("-i", "--input", default="input", help="folder with the input files (default: input)")
ap.add_argument("-o", "--output", default="ligands", help="folder for the PDBQT files (default: ligands)")
ap.add_argument("--conformers", type=int, default=10, help="conformers generated per molecule (default 10)")
ap.add_argument("--jobs", type=int, default=max(1, cpu_count() - 1), help="parallel workers")
ap.add_argument("-y", "--yes", action="store_true", help="do not ask for confirmation")
ARGS = ap.parse_args() if __name__ == "__main__" else ap.parse_args([])

INPUT_DIR, OUTPUT_DIR = ARGS.input, ARGS.output
ERROR_LOG = os.path.join(os.path.dirname(os.path.abspath(OUTPUT_DIR)), "error_log.txt")
FAILED_FILE = os.path.join(os.path.dirname(os.path.abspath(OUTPUT_DIR)), "error_convert.txt")
PROPERTY_CSV = os.path.join(os.path.dirname(os.path.abspath(OUTPUT_DIR)), "ligand_properties.csv")


def log_error(msg):
    with open(ERROR_LOG, "a", encoding="utf-8") as f:
        f.write(msg + "\n")


def log_failed(name):
    with open(FAILED_FILE, "a", encoding="utf-8") as f:
        f.write(name + "\n")


def sanitize(name):
    name = re.sub(r"[^A-Za-z0-9_\-]", "_", name or "ligand").strip("_")
    return name or "ligand"


def mol_name(mol, base, idx):
    try:
        if mol.HasProp("_Name") and mol.GetProp("_Name").strip():
            return sanitize(mol.GetProp("_Name"))
    except Exception:  # noqa: BLE001
        pass
    return f"{base}_{idx}"


def read_input_file(path):
    ext = os.path.splitext(path)[1].lower()
    base = os.path.basename(path).split(".")[0]
    out = []
    try:
        if ext == ".sdf":
            for i, m in enumerate(Chem.SDMolSupplier(path, removeHs=False)):
                if m is not None:
                    out.append((mol_name(m, base, i + 1), m))
        elif ext in (".mol", ".mol2", ".pdb"):
            reader = {".mol": Chem.MolFromMolFile, ".mol2": Chem.MolFromMol2File, ".pdb": Chem.MolFromPDBFile}[ext]
            m = reader(path, removeHs=False)
            if m is not None:
                out.append((base, m))
            else:
                log_failed(base)
        elif ext in (".smi", ".smiles", ".txt", ".csv"):
            with open(path, encoding="utf-8-sig") as f:  # utf-8-sig: tolerate the BOM Excel adds to CSVs
                lines = f.readlines()
            for i, line in enumerate(lines):
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split(",") if "," in line else (line.split("\t") if "\t" in line else line.split())
                smiles = parts[0].strip()
                name = sanitize(parts[1].strip()) if len(parts) > 1 and parts[1].strip() else f"{base}_{i + 1}"
                m = Chem.MolFromSmiles(smiles)
                if m is None:
                    log_failed(name)
                    continue
                out.append((name, m))
        else:
            print(f"Skipping unsupported file: {path}")
    except Exception as e:  # noqa: BLE001
        log_error(f"Failed reading {path}: {e}")
    return out


def best_conformer(mol, n):
    """Embed n conformers, minimise each (MMFF94, UFF fallback) and return a molecule holding the lowest-energy one."""
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n, params=params))
    if not ids:  # large/odd molecules: retry with random coordinates
        params.useRandomCoords = True
        ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n, params=params))
    if not ids:
        raise RuntimeError("conformer generation failed")
    best_id, best_e = None, None
    mp = AllChem.MMFFGetMoleculeProperties(mol)
    for cid in ids:
        if mp is not None:
            ff = AllChem.MMFFGetMoleculeForceField(mol, mp, confId=cid)
        else:
            ff = AllChem.UFFGetMoleculeForceField(mol, confId=cid)
        if ff is None:
            continue
        ff.Minimize(maxIts=2000)
        e = ff.CalcEnergy()
        if best_e is None or e < best_e:
            best_id, best_e = cid, e
    if best_id is None:
        best_id = ids[0]
    single = Chem.Mol(mol)
    single.RemoveAllConformers()
    single.AddConformer(Chem.Conformer(mol.GetConformer(best_id)), assignId=True)
    return single


def to_pdbqt(mol, out_file):
    setups = MoleculePreparation().prepare(mol)
    res = PDBQTWriterLegacy.write_string(setups[0])
    text, ok, err = (res if isinstance(res, tuple) else (res, True, ""))
    if not ok or not text:
        raise RuntimeError(f"Meeko could not write PDBQT: {err}")
    with open(out_file, "w") as f:
        f.write(text)


def process(item):
    name, mol = item
    try:
        Chem.SanitizeMol(mol)
        mol3d = best_conformer(mol, ARGS.conformers)
        to_pdbqt(mol3d, os.path.join(OUTPUT_DIR, name + ".pdbqt"))
        print(f"OK    {name}", flush=True)
        return {"Ligand": name, "MolecularWeight": Descriptors.MolWt(mol3d), "LogP": Descriptors.MolLogP(mol3d),
                "TPSA": Descriptors.TPSA(mol3d), "HDonors": Lipinski.NumHDonors(mol3d),
                "HAcceptors": Lipinski.NumHAcceptors(mol3d), "RotatableBonds": Lipinski.NumRotatableBonds(mol3d)}
    except Exception as e:  # noqa: BLE001
        print(f"FAIL  {name}: {e}", flush=True)
        log_error(f"ERROR processing {name}\n{e}\n{traceback.format_exc()}")
        log_failed(name)
        return None


def main():
    os.makedirs(INPUT_DIR, exist_ok=True)
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    files = sorted(os.path.join(INPUT_DIR, f) for f in os.listdir(INPUT_DIR)
                   if os.path.isfile(os.path.join(INPUT_DIR, f)) and not f.startswith("."))
    if not files:
        sys.exit(f"No files found in {INPUT_DIR}/  (supported: sdf mol mol2 pdb smi smiles txt csv)")
    if not ARGS.yes:
        print(f"Input : {INPUT_DIR}  ({len(files)} file(s))\nOutput: {OUTPUT_DIR}")
        if input("Type 'yes' to start: ").strip().lower() != "yes":
            sys.exit("Cancelled.")
    mols = []
    for p in files:
        mols.extend(read_input_file(p))
    print(f"{len(mols)} molecule(s) found; using {ARGS.jobs} worker(s)", flush=True)
    if not mols:
        sys.exit("No valid molecules found.")
    with Pool(max(1, min(ARGS.jobs, len(mols)))) as pool:
        results = pool.map(process, mols)
    good = [r for r in results if r]
    if good:
        pd.DataFrame(good).to_csv(PROPERTY_CSV, index=False)
    print(f"\nDone: {len(good)} converted, {len(mols) - len(good)} failed. PDBQT files in {OUTPUT_DIR}")
    if len(good) < len(mols):
        print(f"See {ERROR_LOG} and {FAILED_FILE}")


if __name__ == "__main__":
    main()
