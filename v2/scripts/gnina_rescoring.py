#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Optional gnina CNN rescoring of docked poses (one receptor at a time).

Reads   results/docking/<receptor>/*_out.pdbqt   (Vina output, best pose = MODEL 1)
Writes  results/ml_results/<receptor>/  All_Results.csv, High_Confidence.csv, 2 figures, Manuscript_Report.txt

Usage
-----
    python scripts/gnina_rescoring.py 1err                       # run inside the folder that holds results/
    python scripts/gnina_rescoring.py 1err --gnina ./gnina --receptors receptors --vina-cutoff -7 --cnn-cutoff 0.9

gnina is a separate binary:  bash scripts/install_binaries.sh gnina
A ligand is a "likely active" when Vina affinity < --vina-cutoff AND CNN score > --cnn-cutoff.
"""
import argparse
import csv
import glob
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("receptor", nargs="?", help="receptor name (file receptors/<name>.pdbqt)")
ap.add_argument("--gnina", default="", help="path to gnina (default: ./gnina, then PATH)")
ap.add_argument("--receptors", default="receptors", help="folder with receptor .pdbqt files")
ap.add_argument("--out", default=".", help="folder that contains results/ (default: current)")
ap.add_argument("--vina-cutoff", type=float, default=-7.0, help="Vina affinity threshold, kcal/mol (default -7.0)")
ap.add_argument("--cnn-cutoff", type=float, default=0.9, help="CNN score threshold (default 0.9)")
ap.add_argument("--timeout", type=int, default=60, help="seconds allowed per ligand (default 60)")
ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 1), help="parallel gnina processes")
A = ap.parse_args()
VINA_CUTOFF, CNN_CUTOFF, TIMEOUT = A.vina_cutoff, A.cnn_cutoff, A.timeout
FIELDS = ["Ligand", "Vina_Affinity", "CNN_Score", "CNN_Affinity"]


def find_gnina():
    for cand in (A.gnina, "./gnina", os.path.join(A.out, "gnina")):
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return os.path.abspath(cand)
    return shutil.which("gnina")


def clean_pdbqt(src, dst):
    """gnina rejects multi-model files and REMARK lines: keep only the first model's atom/torsion records."""
    keep = ("ATOM", "HETATM", "ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF")
    try:
        with open(src, errors="replace") as f:
            lines = f.readlines()
    except OSError:
        return False
    has_models = any(l.startswith("MODEL") for l in lines)
    out, inside = [], not has_models
    for line in lines:
        if has_models:
            if re.match(r"^MODEL\s+1\s*$", line):
                inside = True
                continue
            if line.startswith("ENDMDL"):
                if inside:
                    break
                continue
        if inside and line.startswith(keep):
            out.append(line)
    if not any(l.startswith(("ATOM", "HETATM")) for l in out):
        return False
    with open(dst, "w") as f:
        f.writelines(out)
    return True


def score_one(job):
    gnina, receptor_file, ligand, clean_dir = job
    name = os.path.basename(ligand)
    clean = os.path.join(clean_dir, "clean_" + name)
    if not clean_pdbqt(ligand, clean):
        return None
    cmd = [gnina, "-r", receptor_file, "-l", clean, "--score_only", "--cpu", "1"]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=TIMEOUT)
    except (subprocess.TimeoutExpired, OSError):
        return None
    d = {"Ligand": name, "Vina_Affinity": None, "CNN_Score": None, "CNN_Affinity": None}
    for line in r.stdout.splitlines():
        line = line.strip()
        try:
            if line.startswith("Affinity:"):
                d["Vina_Affinity"] = float(line.split()[1])
            elif line.startswith("CNNscore:"):
                d["CNN_Score"] = float(line.split(":")[1])
            elif line.startswith("CNNaffinity:"):
                d["CNN_Affinity"] = float(line.split(":")[1])
        except (ValueError, IndexError):
            pass
    return d if d["CNN_Score"] is not None else None


def is_hit(v, c):
    return v < VINA_CUTOFF and c > CNN_CUTOFF


def read_rows(path):
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            try:
                r["Vina_Affinity"], r["CNN_Score"] = float(r["Vina_Affinity"]), float(r["CNN_Score"])
                rows.append(r)
            except (TypeError, ValueError):
                pass
    return rows


def graphs(rows, outdir, name):
    if not rows:
        print("[!] No valid data to plot")
        return 0, 0
    v = [r["Vina_Affinity"] for r in rows]
    c = [r["CNN_Score"] for r in rows]
    act = sum(is_hit(a, b) for a, b in zip(v, c))
    dec = len(rows) - act
    plt.figure(figsize=(10, 8))
    plt.plot(v, c, "o", color="#1f77b4", alpha=0.6, markersize=5, label="Compounds")
    plt.axvline(VINA_CUTOFF, color="red", linestyle="--", label=f"Vina Cutoff ({VINA_CUTOFF})")
    plt.axhline(CNN_CUTOFF, color="green", linestyle="--", label=f"CNN Cutoff ({CNN_CUTOFF})")
    plt.gca().invert_xaxis()
    plt.title(f"{name}: Consensus Scoring Analysis")
    plt.xlabel("Vina Affinity (kcal/mol)")
    plt.ylabel("CNN Score")
    plt.legend(loc="upper left")
    plt.grid(True, linestyle="--", alpha=0.5)
    plt.savefig(os.path.join(outdir, f"{name}_Consensus_Scatter.png"), dpi=300)
    plt.close()
    plt.figure(figsize=(8, 6))
    bars = plt.bar(["Likely Actives", "Decoys/Weak"], [act, dec], color=["#2ca02c", "#d62728"])
    plt.title(f"{name} Screening Summary")
    plt.ylabel("Count")
    for b in bars:
        plt.text(b.get_x() + b.get_width() / 2, b.get_height(), int(b.get_height()), ha="center", va="bottom",
                 fontweight="bold")
    plt.savefig(os.path.join(outdir, f"{name}_Classification_Chart.png"), dpi=300)
    plt.close()
    return act, dec


def main():
    print("=== gnina rescoring ===")
    gnina = find_gnina()
    if not gnina:
        sys.exit("[ERROR] gnina not found. Install it with:  bash scripts/install_binaries.sh gnina")
    name = (A.receptor or input("Enter receptor name (e.g. 8a4v): ")).strip()
    docking_dir = os.path.join(A.out, "results", "docking", name)
    receptor_file = os.path.abspath(os.path.join(A.receptors, f"{name}.pdbqt"))
    outdir = os.path.join(A.out, "results", "ml_results", name)
    clean_dir = os.path.join(outdir, "temp_clean_files")
    if not os.path.isdir(docking_dir):
        sys.exit(f"[ERROR] {docking_dir} not found: dock this receptor first")
    if not os.path.isfile(receptor_file):
        sys.exit(f"[ERROR] receptor file {receptor_file} not found")
    os.makedirs(clean_dir, exist_ok=True)
    main_csv = os.path.join(outdir, f"{name}_All_Results.csv")

    done = set()
    if os.path.exists(main_csv):
        with open(main_csv, newline="") as f:
            done = {r["Ligand"] for r in csv.DictReader(f)}
        print(f"[-] Resuming: {len(done)} ligands already scored")
    todo = [f for f in sorted(glob.glob(os.path.join(docking_dir, "*_out.pdbqt"))) if os.path.basename(f) not in done]
    print(f"[-] Ligands to score: {len(todo)}   (gnina: {gnina})")

    if todo:
        new = not os.path.exists(main_csv) or os.stat(main_csv).st_size == 0
        n_ok = n_hit = 0
        t0 = time.time()
        with open(main_csv, "a", newline="") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS)
            if new:
                w.writeheader()
            with ThreadPoolExecutor(max_workers=A.jobs) as ex:
                futs = [ex.submit(score_one, (gnina, receptor_file, p, clean_dir)) for p in todo]
                for i, fu in enumerate(as_completed(futs), 1):
                    res = fu.result()
                    if res:
                        n_ok += 1
                        n_hit += bool(res["Vina_Affinity"] is not None and is_hit(res["Vina_Affinity"], res["CNN_Score"]))
                        w.writerow(res)
                        f.flush()
                    if i % 20 == 0 or i == len(todo):
                        print(f"    {i}/{len(todo)}  scored={n_ok}  high-confidence={n_hit}  "
                              f"{i / max(time.time() - t0, 1e-9):.1f} lig/s", flush=True)
        if n_ok == 0:
            print("[WARN] gnina scored nothing. Check that it runs (./gnina --version) and try a longer --timeout.")
    shutil.rmtree(clean_dir, ignore_errors=True)

    rows = read_rows(main_csv) if os.path.exists(main_csv) else []
    actives, decoys = graphs(rows, outdir, name)
    hits = sorted((r for r in rows if is_hit(r["Vina_Affinity"], r["CNN_Score"])),
                  key=lambda r: r["CNN_Score"], reverse=True)
    hc = os.path.join(outdir, f"{name}_High_Confidence.csv")
    with open(hc, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows({k: r.get(k) for k in FIELDS} for r in hits)
    with open(os.path.join(outdir, f"{name}_Manuscript_Report.txt"), "w") as f:
        f.write(f"Screening Report for {name}\n===================================\n")
        f.write(f"Total scored: {len(rows)}\nHigh confidence hits: {actives}\n")
        if rows:
            f.write(f"Hit rate: {100 * actives / len(rows):.2f}%\n")
        if hits:
            f.write(f"Top candidate: {hits[0]['Ligand']} (Vina {hits[0]['Vina_Affinity']}, CNN {hits[0]['CNN_Score']})\n")
        f.write(f"Thresholds: Vina < {VINA_CUTOFF}, CNN score > {CNN_CUTOFF}\n")
    print(f"[DONE] {len(hits)} high-confidence hits. Outputs in {outdir}")


if __name__ == "__main__":
    main()
