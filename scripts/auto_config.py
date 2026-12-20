#!/usr/bin/env python
"""
Create AutoDock Vina config files (grid box) automatically, one per receptor.

Modes
-----
  pocket    (default) detect cavities with fpocket and use the best-ranked one (--pocket N picks another)
  ligand    centre the box on a known ligand: --ligand FILE (.pdb .pdbqt .sdf .mol2), or the HETATM
            ligand inside a receptor that is a .pdb file (co-crystal)
  residues  box around chosen residues: --residues A:377,A:346,A:350   (chain:number, or just numbers)
  blind     one box around the whole protein (needs a high --exhaustiveness, e.g. 32)

Examples
--------
  python scripts/auto_config.py --receptors sample_files/receptors --config sample_files/config
  python scripts/auto_config.py --receptors receptors --config config --mode pocket --all-pockets
  python scripts/auto_config.py --receptors receptors --config config --mode ligand --ligand native.pdb --only 1err
  python scripts/auto_config.py --receptors receptors --config config --mode residues --residues A:377,A:346

Writes  <config>/<receptor>_config.txt  (existing files are kept unless --overwrite)
and     <config>/auto_config_summary.csv.   With --all-pockets, the 2nd..5th cavities go to <config>/pockets/.
fpocket is installed by environment.yml (conda).
"""
import argparse
import csv
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--receptors", default="receptors", help="folder with receptor .pdbqt (or .pdb) files")
ap.add_argument("--config", default="config", help="folder where <receptor>_config.txt is written")
ap.add_argument("--mode", choices=["pocket", "ligand", "residues", "blind"], default="pocket")
ap.add_argument("--pocket", type=int, default=1, help="pocket rank to use in pocket mode (default 1 = best)")
ap.add_argument("--all-pockets", action="store_true", help="also write the top 5 pockets to <config>/pockets/")
ap.add_argument("--ligand", help="ligand file for --mode ligand")
ap.add_argument("--residues", help="residues for --mode residues, e.g. A:377,A:346 or 377,346")
ap.add_argument("--only", help="process only this receptor name (without extension)")
ap.add_argument("--padding", type=float, default=None, help="Å added around the pocket/ligand/residues (default 5/5/6)")
ap.add_argument("--min-size", type=float, default=20.0, help="smallest box edge, Å (default 20)")
ap.add_argument("--max-size", type=float, default=40.0, help="largest box edge, Å for pocket/ligand/residues (default 40)")
ap.add_argument("--exhaustiveness", type=int, default=None, help="default 8 (32 for blind)")
ap.add_argument("--num-modes", type=int, default=9)
ap.add_argument("--overwrite", action="store_true", help="replace existing config files")
A = ap.parse_args()

REC_DIR, CFG_DIR = Path(A.receptors), Path(A.config)
CFG_DIR.mkdir(parents=True, exist_ok=True)
EXH = A.exhaustiveness or (32 if A.mode == "blind" else 8)
PAD = A.padding if A.padding is not None else (6.0 if A.mode == "residues" else 5.0)

TYPE2EL = {"A": "C", "OA": "O", "NA": "N", "SA": "S", "HD": "H", "HS": "H", "NS": "N", "CL": "Cl", "BR": "Br",
           "FE": "Fe", "ZN": "Zn", "MG": "Mg", "MN": "Mn", "CA": "Ca", "CU": "Cu"}


def read_pdb_like(path):
    """[(record, name, resname, chain, resnum, element, xyz)] for ATOM/HETATM lines of a pdb/pdbqt."""
    rows = []
    for ln in Path(path).read_text(errors="ignore").splitlines():
        if not ln.startswith(("ATOM", "HETATM")):
            continue
        try:
            xyz = [float(ln[30:38]), float(ln[38:46]), float(ln[46:54])]
        except ValueError:
            continue
        name = ln[12:16].strip()
        if str(path).lower().endswith(".pdbqt"):
            el = TYPE2EL.get(ln[77:79].strip().upper() or ln[76:78].strip().upper(), None)
        else:
            el = ln[76:78].strip().capitalize() or None
        if el is None:
            el = re.sub(r"[^A-Za-z]", "", name)[:1].capitalize() or "C"
        rows.append((ln[:6].strip(), name, ln[17:20].strip(), ln[21].strip(), ln[22:26].strip(), el, xyz))
    return rows


def coords_from_ligand_file(path):
    p = Path(path)
    suf = p.suffix.lower()
    if suf in (".pdb", ".pdbqt", ".ent"):
        return np.array([r[6] for r in read_pdb_like(p) if r[5] != "H"])
    lines = p.read_text(errors="ignore").splitlines()
    pts = []
    if suf in (".sdf", ".mol"):
        n = int(lines[3][:3])
        for ln in lines[4:4 + n]:
            f = ln.split()
            if f[3] != "H":
                pts.append([float(f[0]), float(f[1]), float(f[2])])
    elif suf == ".mol2":
        on = False
        for ln in lines:
            if ln.startswith("@<TRIPOS>"):
                on = ln.strip() == "@<TRIPOS>ATOM"
                continue
            f = ln.split()
            if on and len(f) >= 6 and not f[5].startswith("H"):
                pts.append([float(f[2]), float(f[3]), float(f[4])])
    else:
        sys.exit(f"[ERROR] unsupported ligand format: {p.suffix}")
    return np.array(pts)


def write_clean_pdb(rec_file, out_pdb):
    """Protein-only PDB (no hydrogens, no water/ligands) that fpocket reads, made from a pdb or pdbqt."""
    n = 0
    with open(out_pdb, "w") as fh:
        for rec, name, res, ch, num, el, xyz in read_pdb_like(rec_file):
            if rec != "ATOM" or el == "H":
                continue
            n += 1
            fh.write(f"ATOM  {n % 100000:5d} {name:^4s} {res:>3s} {ch or 'A':1s}{int(num) % 10000:4d}    "
                     f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00          {el:>2s}\n")
        fh.write("END\n")
    return n


def box_from_points(pts, pad, fixed_center=None):
    lo, hi = pts.min(0), pts.max(0)
    centre = pts.mean(0) if fixed_center is None else fixed_center
    size = (hi - lo) + 2 * pad
    size = np.clip(size, A.min_size, A.max_size if A.mode != "blind" else 1e9)
    return centre, size


def parse_fpocket(out_dir, stem):
    info = (out_dir / f"{stem}_info.txt").read_text()
    pockets = []
    for blk in re.split(r"Pocket\s+(\d+)\s*:", info)[1:]:
        pass
    parts = re.split(r"Pocket\s+(\d+)\s*:", info)
    for k in range(1, len(parts), 2):
        rank, body = int(parts[k]), parts[k + 1]
        g = lambda key: float(re.search(key + r"\s*:\s*([-\d.]+)", body).group(1))  # noqa: E731
        pockets.append(dict(rank=rank, score=g("Score"), drug=g("Druggability Score"), vol=g("Volume")))
    return pockets


def pockets_for(rec_file):
    """Run fpocket and return a list of dicts with centre/size per pocket."""
    exe = shutil.which("fpocket")
    if not exe:
        sys.exit("[ERROR] fpocket not found. Use the conda environment (conda activate vina_pipeline); "
                 "it is installed by environment.yml, or run:  conda install -c conda-forge fpocket")
    with tempfile.TemporaryDirectory() as td:
        pdb = Path(td) / "rec.pdb"
        write_clean_pdb(rec_file, pdb)
        subprocess.run([exe, "-f", str(pdb)], cwd=td, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=900)
        out = Path(td) / "rec_out"
        if not (out / "rec_info.txt").exists():
            return []
        res = []
        for p in parse_fpocket(out, "rec"):
            atm = out / "pockets" / f"pocket{p['rank']}_atm.pdb"
            vert = out / "pockets" / f"pocket{p['rank']}_vert.pqr"
            if not atm.exists():
                continue
            pts = np.array([r[6] for r in read_pdb_like(atm)])
            if len(pts) == 0:
                continue
            centre = pts.mean(0)
            if vert.exists():  # centre of the alpha-sphere cluster = the cavity itself
                vp = [[float(x) for x in ln.split()[5:8]] for ln in vert.read_text().splitlines() if ln.startswith("ATOM")]
                if vp:
                    centre = np.array(vp).mean(0)
            _, size = box_from_points(pts, PAD, centre)
            res.append({**p, "centre": centre, "size": size})
        return res


def write_cfg(path, rec_name, rec_file_name, centre, size, note):
    path.write_text(
        f"# {note}\n"
        f"receptor = {rec_file_name}\n"
        f"exhaustiveness = {EXH}\n"
        f"num_modes = {A.num_modes}\n"
        f"center_x = {centre[0]:.3f}\n"
        f"center_y = {centre[1]:.3f}\n"
        f"center_z = {centre[2]:.3f}\n"
        f"size_x = {size[0]:.3f}\n"
        f"size_y = {size[1]:.3f}\n"
        f"size_z = {size[2]:.3f}\n")


files = sorted(p for p in REC_DIR.iterdir() if p.suffix.lower() in (".pdbqt", ".pdb"))
if A.only:
    files = [p for p in files if p.stem == A.only]
if not files:
    sys.exit(f"[ERROR] no receptor files found in {REC_DIR}" + (f" named {A.only}" if A.only else ""))
if A.mode == "ligand" and A.ligand and len(files) > 1:
    sys.exit("[ERROR] --ligand is for one receptor: add  --only <receptor name>")

summary = []
for f in files:
    name = f.stem
    cfg = CFG_DIR / f"{name}_config.txt"
    if cfg.exists() and not A.overwrite:
        print(f"[KEEP] {cfg.name} exists (use --overwrite to replace)")
        continue
    info = ""
    centre = size = None
    try:
        if A.mode == "pocket":
            pk = pockets_for(f)
            if not pk:
                print(f"[WARN] {name}: fpocket found no pockets; use --mode blind or --mode residues")
                continue
            if A.pocket > len(pk):
                print(f"[WARN] {name}: only {len(pk)} pockets found; using pocket 1")
            sel = pk[min(A.pocket, len(pk)) - 1]
            centre, size = sel["centre"], sel["size"]
            info = (f"fpocket pocket {sel['rank']} of {len(pk)} (score {sel['score']:.2f}, "
                    f"druggability {sel['drug']:.2f}, volume {sel['vol']:.0f} A^3)")
            print(f"[OK] {name}: {len(pk)} pockets; pocket {sel['rank']} druggability {sel['drug']:.2f}")
            for q in pk[:8]:
                print(f"       pocket {q['rank']}: score {q['score']:.2f}  drug {q['drug']:.2f}  vol {q['vol']:.0f}  "
                      f"centre {q['centre'][0]:.1f} {q['centre'][1]:.1f} {q['centre'][2]:.1f}")
            if A.all_pockets:
                (CFG_DIR / "pockets").mkdir(exist_ok=True)
                for q in pk[:5]:
                    write_cfg(CFG_DIR / "pockets" / f"{name}_pocket{q['rank']}_config.txt", name, f.name,
                              q["centre"], q["size"], f"fpocket pocket {q['rank']}")
        elif A.mode == "ligand":
            if A.ligand:
                pts = coords_from_ligand_file(A.ligand)
                info = f"around ligand {Path(A.ligand).name}"
            else:
                if f.suffix.lower() != ".pdb":
                    sys.exit("[ERROR] --mode ligand needs --ligand FILE (a .pdbqt receptor has no ligand inside)")
                het = [r for r in read_pdb_like(f) if r[0] == "HETATM" and r[2] not in ("HOH", "WAT", "NA", "CL", "K", "MG", "ZN", "CA")]
                if not het:
                    print(f"[WARN] {name}: no HETATM ligand in receptor; give --ligand FILE")
                    continue
                keys = {}
                for r in het:
                    keys.setdefault((r[2], r[3], r[4]), []).append(r[6])
                best = max(keys, key=lambda k: len(keys[k]))
                pts = np.array(keys[best])
                info = f"around co-crystal ligand {best[0]} {best[1]}{best[2]}"
            centre, size = box_from_points(pts, PAD)
            print(f"[OK] {name}: {info}")
        elif A.mode == "residues":
            if not A.residues:
                sys.exit("[ERROR] --mode residues needs --residues A:377,A:346,...")
            want = set()
            for tok in A.residues.split(","):
                ch, _, num = tok.strip().rpartition(":")
                want.add((ch.strip(), num.strip()))
            pts = np.array([r[6] for r in read_pdb_like(f) if r[0] == "ATOM" and
                            ((r[3], r[4]) in want or ("", r[4]) in want)])
            if len(pts) == 0:
                print(f"[WARN] {name}: none of the residues {A.residues} found")
                continue
            centre, size = box_from_points(pts, PAD)
            info = f"around residues {A.residues}"
            print(f"[OK] {name}: {info}")
        else:  # blind
            pts = np.array([r[6] for r in read_pdb_like(f) if r[0] == "ATOM"])
            centre, size = box_from_points(pts, 8.0)
            info = "whole protein (blind docking)"
            print(f"[OK] {name}: blind box {size[0]:.0f} x {size[1]:.0f} x {size[2]:.0f} A, exhaustiveness {EXH}")
    except SystemExit:
        raise
    except Exception as e:  # noqa: BLE001
        print(f"[WARN] {name}: {e}")
        continue
    write_cfg(cfg, name, f.name, centre, size, f"auto_config.py, {info}")
    summary.append([name, A.mode, *[f"{v:.3f}" for v in centre], *[f"{v:.3f}" for v in size], info])

if summary:
    sp = CFG_DIR / "auto_config_summary.csv"
    new = not sp.exists()
    with open(sp, "a", newline="") as fh:
        w = csv.writer(fh)
        if new:
            w.writerow(["receptor", "mode", "center_x", "center_y", "center_z", "size_x", "size_y", "size_z", "note"])
        w.writerows(summary)
    print(f"\n{len(summary)} config file(s) written to {CFG_DIR}")
    big = [s for s in summary if max(map(float, s[5:8])) > 30 and A.mode != "blind"]
    if big:
        print("NOTE: boxes larger than ~30 Å search a big volume; consider exhaustiveness 16-32 (--exhaustiveness).")
