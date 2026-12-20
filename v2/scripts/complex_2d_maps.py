#!/usr/bin/env python
"""
2D interaction maps (LigPlot-style) for every top-N complex of every receptor.

For each  results/top_N/<receptor>/<ligand>_best_complex.pdb  it draws the ligand as a 2D structure
in the centre and the interacting residues around it, joined by coloured lines
(hydrogen bonds, hydrophobic contacts, salt bridges, pi-stacking, pi-cation, halogen bonds).
Interactions come from the PLIP table written by vina_analysis.py.

Usage (from anywhere):
    python scripts/complex_2d_maps.py --out my_results
Output:
    <out>/results/maps_2d/<receptor>/<ligand>_2D_map.png  (+ .svg, 300 dpi PNG)
    <out>/results/maps_2d/<receptor>/<receptor>_top_maps_overview.png   (contact sheet)
"""
import argparse
import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Circle
from rdkit import Chem
from rdkit.Chem import AllChem

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--out", default=".", help="folder that contains results/ (default: current)")
ap.add_argument("--dpi", type=int, default=300)
A = ap.parse_args()

RES = Path(A.out).resolve() / "results"
TOP = RES / "top_N"
PLIP_CSV = RES / "interactions" / "plip_interactions_all.csv"
SCORES = RES / "summary" / "vina_best_scores.csv"
OUT = RES / "maps_2d"

if not TOP.is_dir():
    sys.exit(f"[ERROR] {TOP} not found. Run docking and the analysis step first.")
if not PLIP_CSV.exists():
    sys.exit(f"[ERROR] {PLIP_CSV} not found. The analysis step (PLIP) must finish first.")

plip = pd.read_csv(PLIP_CSV)
plip["ligand"] = plip["ligand"].astype(str)
scores = pd.read_csv(SCORES) if SCORES.exists() else pd.DataFrame(columns=["receptor", "ligand", "energy"])
scores["ligand"] = scores["ligand"].astype(str)

STYLE = {  # colour, line style, label
    "hydrogen_bond": ("#1f77b4", (0, (5, 3)), "Hydrogen bond"),
    "hydrophobic": ("#2ca02c", (0, (1, 2)), "Hydrophobic"),
    "salt_bridge": ("#d62728", "-", "Salt bridge"),
    "pi_stack": ("#ff7f0e", "-.", "π-stacking"),
    "pi_cation": ("#9467bd", "-.", "π-cation"),
    "halogen_bond": ("#17becf", "--", "Halogen bond"),
    "water_bridge": ("#7f7f7f", "--", "Water bridge"),
    "metal_complex": ("#8c564b", "-", "Metal complex"),
}
ATOM_COL = {"N": "#2040c0", "O": "#d02020", "S": "#b8a000", "F": "#30a030", "Cl": "#30a030",
            "Br": "#a04020", "P": "#e07000"}
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
       "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
       "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


def ligand_from_pdbqt(pdbqt):
    """Ligand with bond orders and the pose's own 3D coordinates (via Open Babel)."""
    with tempfile.TemporaryDirectory() as td:
        sdf = Path(td) / "l.sdf"
        subprocess.run(["obabel", str(pdbqt), "-O", str(sdf)], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, timeout=120)
        mol = next(iter(Chem.SDMolSupplier(str(sdf), removeHs=False)), None)
    if mol is None:
        return None
    mol = Chem.RemoveHs(mol, sanitize=False)
    try:
        Chem.SanitizeMol(mol)
    except Exception:  # noqa: BLE001
        pass
    return mol


def protein_atoms(complex_pdb):
    """{(chain, resnum): ndarray of atom xyz} for ATOM records."""
    d = {}
    for line in Path(complex_pdb).read_text().splitlines():
        if line.startswith("ATOM"):
            key = (line[21].strip(), int(line[22:26]))
            d.setdefault(key, []).append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return {k: np.array(v) for k, v in d.items()}


def align_2d_to_3d(xy2d, xyz):
    """Rotate/reflect the RDKit 2D depiction so it resembles the view of the pose looking down its plane."""
    c3 = xyz - xyz.mean(0)
    _, _, vt = np.linalg.svd(c3, full_matrices=False)
    proj = c3 @ vt[:2].T                       # view along the smallest-variance axis
    c2 = xy2d - xy2d.mean(0)
    best = None
    for flip in (1, -1):
        m = c2 * np.array([flip, 1])
        u, s, vt2 = np.linalg.svd(m.T @ proj)  # Procrustes (rotation only, after the flip)
        r = u @ vt2
        if np.linalg.det(r) < 0:
            u[:, -1] *= -1
            r = u @ vt2
        err = np.linalg.norm(m @ r - proj)
        if best is None or err < best[0]:
            best = (err, m @ r)
    return best[1]


def spread_angles(angles, min_sep):
    """Push angles apart (radians) so neighbours on the circle are at least min_sep apart (order kept)."""
    n = len(angles)
    if n < 2:
        return list(angles)
    ang = np.mod(np.array(angles, float), 2 * math.pi)
    order = np.argsort(ang)
    a = ang[order]
    gaps = np.diff(np.append(a, a[0] + 2 * math.pi))
    cut = int(np.argmax(gaps))                      # open the circle at its largest gap
    a = np.roll(a, -(cut + 1))
    idx = np.roll(order, -(cut + 1))
    a = np.unwrap(a)
    for _ in range(5000):
        moved = False
        for i in range(n - 1):
            gap = a[i + 1] - a[i]
            if gap < min_sep - 1e-9:
                push = (min_sep - gap) / 2
                a[i] -= push
                a[i + 1] += push
                moved = True
        if not moved:
            break
    out = np.empty(n)
    out[idx] = a
    return list(out)


def draw_map(ax, mol, xyz, inter, prot, title):
    conf = mol.GetConformer()
    n = mol.GetNumAtoms()
    AllChem.Compute2DCoords(mol)
    xy2 = np.array([[mol.GetConformer().GetAtomPosition(i).x, mol.GetConformer().GetAtomPosition(i).y]
                    for i in range(n)])
    xy = align_2d_to_3d(xy2, xyz)
    bl = np.mean([np.linalg.norm(xy[b.GetBeginAtomIdx()] - xy[b.GetEndAtomIdx()]) for b in mol.GetBonds()] or [1.0])
    xy = xy / bl                                   # bond length = 1
    centre = xy.mean(0)
    xy = xy - centre
    radius_lig = np.linalg.norm(xy, axis=1).max()
    R = radius_lig + 2.6
    NODE_R = 0.78                                  # residue circle radius, in bond lengths

    # ligand bonds
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        p, q = xy[i], xy[j]
        d = q - p
        nrm = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1)
        order = b.GetBondTypeAsDouble()
        offs = {1: [0], 1.5: [-0.07, 0.07], 2: [-0.07, 0.07], 3: [-0.12, 0, 0.12]}.get(order, [0])
        for o in offs:
            ax.plot([p[0] + nrm[0] * o, q[0] + nrm[0] * o], [p[1] + nrm[1] * o, q[1] + nrm[1] * o],
                    color="#303030", lw=2.0, solid_capstyle="round", zorder=3)
    for a in mol.GetAtoms():
        sym = a.GetSymbol()
        if sym != "C":
            x, y = xy[a.GetIdx()]
            ax.text(x, y, sym, ha="center", va="center", fontsize=10, fontweight="bold",
                    color=ATOM_COL.get(sym, "#444"), zorder=5,
                    bbox=dict(boxstyle="circle,pad=0.12", fc="white", ec="none"))

    # residues -> anchor atom, angle
    nodes = []
    for (chain, resnum, resname), rows in inter.groupby(["chain", "residue_number", "residue_name"]):
        atoms = prot.get((str(chain).strip(), int(resnum)))
        if atoms is None:
            continue
        dist = np.linalg.norm(xyz[:, None, :] - atoms[None, :, :], axis=2)
        anchor = int(np.unravel_index(dist.argmin(), dist.shape)[0])
        v = xy[anchor]
        ang = math.atan2(v[1], v[0]) if np.linalg.norm(v) > 1e-6 else 0.0
        nodes.append(dict(label=f"{resname}{int(resnum)}", chain=chain, anchor=anchor, ang=ang,
                          rows=rows, mind=float(dist.min())))
    if not nodes:
        ax.text(0, 0, "no interactions", ha="center")
        ax.set_axis_off()
        return
    R = max(R, len(nodes) * (2 * NODE_R + 0.35) / (2 * math.pi * 0.92))   # room for every residue circle
    min_sep = (2 * NODE_R + 0.3) / R
    new = spread_angles([nd["ang"] for nd in nodes], min_sep)
    for nd, a in zip(nodes, new):
        nd["pos"] = np.array([R * math.cos(a), R * math.sin(a)])

    # interaction lines + residue nodes
    for nd in nodes:
        types = list(dict.fromkeys(nd["rows"]["interaction_type"]))
        p, q = xy[nd["anchor"]], nd["pos"]
        d = q - p
        nrm = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1)
        for k, t in enumerate(types):
            col, ls, _ = STYLE.get(t, ("#555", "-", t))
            off = (k - (len(types) - 1) / 2) * 0.09
            ax.plot([p[0] + nrm[0] * off, q[0] + nrm[0] * off], [p[1] + nrm[1] * off, q[1] + nrm[1] * off],
                    color=col, ls=ls, lw=1.8, zorder=2)
            if t in ("hydrogen_bond", "salt_bridge", "halogen_bond", "pi_cation"):
                dd = nd["rows"][nd["rows"]["interaction_type"] == t]["distance"].dropna()
                if len(dd):
                    m = (p + q) / 2 + nrm * off
                    ax.text(m[0], m[1], f"{float(dd.min()):.1f}", fontsize=7.5, color=col, ha="center",
                            va="center", zorder=4, bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.9))
        main = types[0]
        col = STYLE.get(main, ("#555",))[0]
        ax.add_patch(Circle(q, NODE_R, fc="white", ec=col, lw=2.2, zorder=6))
        ax.text(q[0], q[1], nd["label"] + ("" if not nd["chain"] or str(nd["chain"]) == "A" else f"\n({nd['chain']})"),
                ha="center", va="center", fontsize=7.5, fontweight="bold", zorder=7)

    lim = R + 1.8
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.set_title(title, fontsize=11, fontweight="bold")
    used = sorted({t for nd in nodes for t in nd["rows"]["interaction_type"]})
    ax.legend(handles=[Line2D([0], [0], color=STYLE.get(t, ("#555", "-", t))[0], ls=STYLE.get(t, ("#555", "-", t))[1],
                              lw=2, label=STYLE.get(t, ("#555", "-", t))[2]) for t in used],
              loc="lower center", bbox_to_anchor=(0.5, -0.06), ncol=min(len(used), 3), frameon=False, fontsize=8.5)


made = 0
for rec_dir in sorted(p for p in TOP.iterdir() if p.is_dir()):
    rec = rec_dir.name
    sheet = []
    for cx in sorted(rec_dir.glob("*_best_complex.pdb")):
        lig = cx.name[: -len("_best_complex.pdb")]
        pdbqt = rec_dir / f"{lig}_best.pdbqt"
        sub = plip[(plip["receptor"].astype(str) == rec) & (plip["ligand"] == lig)]
        if not pdbqt.exists() or sub.empty:
            print(f"[SKIP] {rec}/{lig}: no pose file or no interactions found")
            continue
        mol = ligand_from_pdbqt(pdbqt)
        if mol is None or mol.GetNumAtoms() < 3:
            print(f"[SKIP] {rec}/{lig}: could not read ligand")
            continue
        xyz = np.array([list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])
        e = scores[(scores["receptor"].astype(str) == rec) & (scores["ligand"] == lig)]["energy"]
        title = f"{lig}  ·  {rec}" + (f"  ·  Vina {float(e.min()):.2f} kcal/mol" if len(e) else "")
        fig, ax = plt.subplots(figsize=(8, 8.4))
        try:
            draw_map(ax, mol, xyz, sub, protein_atoms(cx), title)
        except Exception as ex:  # noqa: BLE001
            plt.close(fig)
            print(f"[WARN] {rec}/{lig}: map failed ({ex})")
            continue
        safe = re.sub(r"[^\w.=+-]", "_", lig)
        d = OUT / rec
        d.mkdir(parents=True, exist_ok=True)
        fig.savefig(d / f"{safe}_2D_map.png", dpi=A.dpi, bbox_inches="tight", facecolor="white")
        fig.savefig(d / f"{safe}_2D_map.svg", bbox_inches="tight", facecolor="white")
        plt.close(fig)
        sheet.append(d / f"{safe}_2D_map.png")
        made += 1
        print(f"[OK] {rec}/{lig}")
    if sheet:  # contact sheet of all maps of this receptor
        cols = min(3, len(sheet))
        rows = math.ceil(len(sheet) / cols)
        fig, axs = plt.subplots(rows, cols, figsize=(6.5 * cols, 6.8 * rows), squeeze=False)
        for ax in axs.ravel():
            ax.axis("off")
        for ax, f in zip(axs.ravel(), sheet):
            ax.imshow(plt.imread(f))
        fig.suptitle(f"{rec}: 2D interaction maps of the top complexes", fontsize=14, fontweight="bold")
        fig.tight_layout()
        fig.savefig(OUT / rec / f"{rec}_top_maps_overview.png", dpi=150, facecolor="white")
        plt.close(fig)

print(f"\n{made} 2D maps written to {OUT}")
if made == 0:
    sys.exit(1)
