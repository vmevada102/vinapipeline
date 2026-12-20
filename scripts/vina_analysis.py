#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-docking analysis for the AutoDock Vina pipeline.

Reads the Vina logs in  <out>/results/docking/<receptor>/<ligand>_log.txt  and writes
everything else under <out>/results/ :

  summary/       best scores, energy / rank matrices, Borda + weighted consensus,
                 bootstrap confidence intervals, heatmaps, captions, Methods/Results text
  top_N/         best pose of the Top-N ligands per receptor (PDBQT, PDB, complex PDB)
  interactions/  PLIP XML + tables, residue heatmaps, fingerprints, PCA, ProLIF

Usage
-----
    python scripts/vina_analysis.py --receptors receptors --top-n 20 [--out .]

Every optional step (PLIP, PCA, ProLIF) degrades gracefully: if it cannot run, a clear
message is printed and the rest of the analysis still completes.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import warnings
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

warnings.filterwarnings("ignore")

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

# ----------------------------------------------------------------------------
# arguments
# ----------------------------------------------------------------------------
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--out", default=".", help="output root; results/ is created inside it (default: current folder)")
ap.add_argument("--receptors", default="receptors", help="folder with the receptor .pdbqt files")
ap.add_argument("--top-n", type=int, default=int(os.getenv("TOP_N_ANALYSIS", "20")),
                help="number of top ligands for heatmaps, poses and interaction analysis")
ap.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 1), help="parallel PLIP jobs")
args = ap.parse_args()

OUT = Path(args.out).resolve()
REC_DIR = Path(args.receptors).resolve()
TOP_N = max(1, args.top_n)

RES = OUT / "results"
DOCK = RES / "docking"
SUMMARY = RES / "summary"
SUM_FIG = SUMMARY / "figures"
TOP_DIR = RES / "top_N"
INT_DIR = RES / "interactions"
INT_FIG = INT_DIR / "figures"
PLIP_BASE = INT_DIR / "plip"
for d in (SUMMARY, SUM_FIG, TOP_DIR, INT_DIR, INT_FIG, PLIP_BASE):
    d.mkdir(parents=True, exist_ok=True)

CAPTIONS = []  # (figure file name, caption)


def caption(fig_path, text):
    """Write the caption next to the figure and remember it for the master list."""
    fig_path = Path(fig_path)
    fig_path.with_suffix(fig_path.suffix + ".caption.txt").write_text(text + "\n", encoding="utf-8")
    CAPTIONS.append((fig_path.name, text))


def say(msg):
    print(msg, flush=True)


# ----------------------------------------------------------------------------
# 1. parse Vina logs -> best score per ligand/receptor
# ----------------------------------------------------------------------------
SCORE_RE = re.compile(r"^\s*(\d+)\s+(-?\d+\.\d+)")
rows = []
if DOCK.is_dir():
    for rdir in sorted(p for p in DOCK.iterdir() if p.is_dir()):
        for log in sorted(rdir.glob("*_log.txt")):
            ligand = log.name[: -len("_log.txt")]
            with open(log, errors="replace") as fh:
                for line in fh:
                    m = SCORE_RE.match(line)
                    if m and m.group(1) == "1":
                        rows.append([rdir.name, ligand, float(m.group(2))])
                        break
if not rows:
    sys.exit(f"[ERROR] No docking results found in {DOCK}. Run the docking step first.")

df = pd.DataFrame(rows, columns=["receptor", "ligand", "energy"])
df.to_csv(SUMMARY / "vina_best_scores.csv", index=False)
receptors = list(df["receptor"].unique())
say(f"[1/9] {len(df)} docking results: {df['ligand'].nunique()} ligands x {len(receptors)} receptors")

energy_matrix = df.pivot(index="ligand", columns="receptor", values="energy")
energy_matrix.to_csv(SUMMARY / "ligand_receptor_binding_energy_matrix.csv")

# ----------------------------------------------------------------------------
# 2. ranks, Borda consensus, weighted consensus
# ----------------------------------------------------------------------------
df["rank"] = df.groupby("receptor")["energy"].rank(method="min", ascending=True)
rank_matrix = df.pivot(index="ligand", columns="receptor", values="rank")
rank_matrix.to_csv(SUMMARY / "ligand_receptor_rank_matrix.csv")

borda = pd.DataFrame(index=rank_matrix.index)
for rec in rank_matrix.columns:
    borda[rec] = rank_matrix[rec].max() - rank_matrix[rec] + 1
borda["consensus_score"] = borda.sum(axis=1)
final_ranking = borda.sort_values("consensus_score", ascending=False)
final_ranking.to_csv(SUMMARY / "ligand_consensus_ranking.csv")

# Edit these to give an important receptor more weight, e.g. receptor_weights["7tob"] = 2.0
receptor_weights = {rec: 1.0 for rec in rank_matrix.columns}
weighted = pd.DataFrame(index=rank_matrix.index)
for rec in rank_matrix.columns:
    weighted[rec] = receptor_weights.get(rec, 1.0) * (rank_matrix[rec].max() - rank_matrix[rec] + 1)
weighted["weighted_consensus"] = weighted.sum(axis=1)
weighted.sort_values("weighted_consensus", ascending=False).to_csv(SUMMARY / "ligand_weighted_consensus.csv")

# rank heatmap (top 50 by consensus)
n_rank = min(50, len(rank_matrix))
rank_heat = rank_matrix.loc[final_ranking.head(n_rank).index]
plt.figure(figsize=(max(4, rank_heat.shape[1] * 1.2), max(3, rank_heat.shape[0] * 0.35)))
sns.heatmap(rank_heat, cmap="viridis_r", annot=False, linewidths=0.2)
plt.title(f"Top-{n_rank} Ligand Rank Heatmap (Lower = Better)")
plt.xlabel("Receptor")
plt.ylabel("Ligand")
plt.tight_layout()
f = SUM_FIG / "rank_heatmap_top50.png"
plt.savefig(f, dpi=300)
plt.close()
caption(f, f"Rank heatmap of the top {n_rank} ligands by Borda consensus across {len(receptors)} receptors. "
           f"Lower rank (darker) means stronger predicted binding relative to the other ligands.")


# ----------------------------------------------------------------------------
# 3. bootstrap confidence intervals of the consensus score
# ----------------------------------------------------------------------------
def bootstrap_consensus(data, recs, n_boot=500, seed=42):
    rng = np.random.default_rng(seed)
    scores = {lig: [] for lig in data["ligand"].unique()}
    for _ in range(n_boot):
        sampled = rng.choice(recs, size=len(recs), replace=True)
        temp = data[data["receptor"].isin(sampled)]
        ranks = temp.groupby("receptor")["energy"].rank(method="min")
        rm = temp.assign(rank=ranks).pivot(index="ligand", columns="receptor", values="rank")
        total = (rm.max() - rm + 1).sum(axis=1)
        for lig, val in total.items():
            scores[lig].append(val)
    return scores


boot = bootstrap_consensus(df, np.array(receptors))
ci = [[lig, np.mean(v), np.percentile(v, 2.5), np.percentile(v, 97.5)] for lig, v in boot.items() if v]
pd.DataFrame(ci, columns=["ligand", "mean_score", "CI_low", "CI_high"]) \
    .sort_values("mean_score", ascending=False).to_csv(SUMMARY / "ligand_consensus_bootstrap_CI.csv", index=False)
say("[2/9] Rankings, consensus and bootstrap CI written")

# ----------------------------------------------------------------------------
# 4. Top-N selection and binding-energy heatmap (never the full matrix)
# ----------------------------------------------------------------------------
top_ligands = df.groupby("ligand")["energy"].mean().sort_values().head(TOP_N).index
plot_data = energy_matrix.loc[top_ligands]
plt.figure(figsize=(max(6, len(receptors) * 1.2 + 3), max(6, len(top_ligands) * 0.3)))
sns.heatmap(plot_data, cmap="viridis_r", annot=len(top_ligands) <= 50,
            cbar_kws={"label": "Binding Energy (kcal/mol)"})
plt.title(f"Top {TOP_N} Ligand-Receptor Binding Energy Heatmap")
plt.xlabel("Receptor")
plt.ylabel("Ligand")
plt.tight_layout()
heatmap_top = SUM_FIG / f"top{TOP_N}_binding_energy_heatmap.png"
plt.savefig(heatmap_top, dpi=300)
plt.close()
caption(heatmap_top, f"Binding energy heatmap for the top {TOP_N} ligands ranked by mean docking score across "
                     f"{len(receptors)} receptors. Lower (more negative) values indicate stronger predicted binding.")
say(f"[3/9] Top-{TOP_N} heatmap written")


# ----------------------------------------------------------------------------
# 5. best poses and protein-ligand complexes
# ----------------------------------------------------------------------------
def extract_best_pose(vina_pdbqt, out_pdbqt):
    """Copy MODEL 1 (best pose) of a Vina multi-model PDBQT."""
    write = False
    with open(vina_pdbqt, errors="replace") as inp, open(out_pdbqt, "w") as out:
        for line in inp:
            if re.match(r"^MODEL\s+1\s*$", line):
                write = True
                continue
            if line.startswith("MODEL"):
                break
            if write and not line.startswith("ENDMDL"):
                out.write(line)


def pdbqt_to_pdb(pdbqt_file, pdb_file):
    """Keep ATOM/HETATM records and cut the AutoDock charge/type columns."""
    with open(pdbqt_file, errors="replace") as inp, open(pdb_file, "w") as out:
        for line in inp:
            if line.startswith(("ATOM", "HETATM")):
                out.write(line[:66].rstrip() + "\n")
        out.write("END\n")


def make_complex(receptor_pdbqt, ligand_pdb, complex_pdb):
    with open(complex_pdb, "w") as out:
        with open(receptor_pdbqt, errors="replace") as r:
            for line in r:
                if line.startswith(("ATOM", "HETATM")):
                    out.write(line[:66].rstrip() + "\n")
        with open(ligand_pdb) as lig:
            for line in lig:
                if line.startswith(("ATOM", "HETATM")):
                    out.write("HETATM" + line[6:])  # PLIP only treats HETATM records as ligands
        out.write("END\n")


n_complex = 0
for receptor in receptors:
    rec_pdbqt = REC_DIR / f"{receptor}.pdbqt"
    if not rec_pdbqt.exists():
        say(f"[WARN] receptor file {rec_pdbqt} not found; skipping complexes for {receptor}")
        continue
    rdir = TOP_DIR / receptor
    rdir.mkdir(parents=True, exist_ok=True)
    for lig in top_ligands:
        src = DOCK / receptor / f"{lig}_out.pdbqt"
        if not src.exists():
            continue
        best = rdir / f"{lig}_best.pdbqt"
        extract_best_pose(src, best)
        lig_pdb = best.with_suffix(".pdb")
        pdbqt_to_pdb(best, lig_pdb)
        make_complex(rec_pdbqt, lig_pdb, rdir / f"{lig}_best_complex.pdb")
        n_complex += 1
say(f"[4/9] {n_complex} best-pose complexes built in {TOP_DIR}")

# ----------------------------------------------------------------------------
# 6. PLIP (parallel) and XML parsing
# ----------------------------------------------------------------------------
PLIP = shutil.which("plip") or str(Path(sys.executable).parent / "plip")
if not Path(PLIP).exists() and not shutil.which(PLIP):
    PLIP = None

plip_df = pd.DataFrame()
if PLIP is None:
    say("[WARN] PLIP not found: interaction analysis skipped. Activate the vina_pipeline environment "
        "(conda activate vina_pipeline) and run again.")
else:
    def run_plip(cx):
        ligand = cx.stem[: -len("_best_complex")]
        outdir = PLIP_BASE / cx.parent.name / ligand
        outdir.mkdir(parents=True, exist_ok=True)
        if list(outdir.glob("*_report.xml")):  # resume
            return
        try:
            subprocess.run([PLIP, "-f", str(cx), "-o", str(outdir), "--xml", "--silent"],
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=600)
        except Exception as e:  # noqa: BLE001
            say(f"[WARN] PLIP failed for {cx.name}: {e}")

    complexes = sorted(TOP_DIR.rglob("*_complex.pdb"))
    say(f"[5/9] Running PLIP on {len(complexes)} complexes ...")
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        list(ex.map(run_plip, complexes))

    BLOCKS = {
        "hydrogen_bonds": "hydrogen_bond",
        "hydrophobic_interactions": "hydrophobic",
        "salt_bridges": "salt_bridge",
        "pi_stacks": "pi_stack",
        "pi_cation_interactions": "pi_cation",
        "halogen_bonds": "halogen_bond",
        "metal_complexes": "metal_complex",
        "water_bridges": "water_bridge",
    }
    irows = []
    for rec_dir in sorted(p for p in PLIP_BASE.iterdir() if p.is_dir()):
        for lig_dir in sorted(p for p in rec_dir.iterdir() if p.is_dir()):
            xmls = list(lig_dir.glob("*_report.xml"))
            if not xmls:
                continue
            try:
                root = ET.parse(xmls[0]).getroot()
            except Exception:  # noqa: BLE001
                continue
            for block, name in BLOCKS.items():
                for node in root.iter(block):
                    for item in node:
                        irows.append([rec_dir.name, lig_dir.name, name,
                                      item.findtext("reschain", default="NA"),
                                      item.findtext("resnr", default="NA"),
                                      item.findtext("restype", default="NA"),
                                      (item.findtext("dist") or item.findtext("dist_d-a") or item.findtext("distance") or ""),
                                      item.findtext("angle", default="")])
    if irows:
        plip_df = pd.DataFrame(irows, columns=["receptor", "ligand", "interaction_type", "chain",
                                               "residue_number", "residue_name", "distance", "angle"])
        plip_df.to_csv(INT_DIR / "plip_interactions_all.csv", index=False)
        plip_df.groupby(["receptor", "interaction_type"]).size().reset_index(name="count") \
               .to_csv(INT_DIR / "plip_interaction_summary.csv", index=False)
        say(f"      PLIP: {len(plip_df)} interactions parsed")
    else:
        say("[WARN] PLIP finished but found no interactions; interaction figures skipped.")

# ----------------------------------------------------------------------------
# 7. interaction analyses (need PLIP table)
# ----------------------------------------------------------------------------
n_clusters = None
interaction_types = []
if not plip_df.empty:
    idf = plip_df.copy()
    idf["residue"] = idf["residue_name"].astype(str) + idf["residue_number"].astype(str) + ":" + idf["chain"].astype(str)
    interaction_types = sorted(idf["interaction_type"].unique())


    def heat(data, title, path, cap):
        plt.figure(figsize=(12, max(6, 0.35 * data.shape[0])))
        sns.heatmap(data, cmap="viridis", linewidths=0.2, cbar_kws={"label": "Interaction count"})
        plt.title(title)
        plt.xlabel("Protein Residue")
        plt.ylabel("Ligand")
        plt.tight_layout()
        plt.savefig(path, dpi=300)
        plt.close()
        caption(path, cap)


    def cap_top(mat, n=20):
        return mat[mat.sum().sort_values(ascending=False).head(n).index] if mat.shape[1] > 50 else mat


    # overall
    mat = idf.groupby(["ligand", "residue"]).size().unstack(fill_value=0)
    suffix = "_top20" if mat.shape[1] > 50 else ""
    mat = cap_top(mat)
    heat(mat, "Residue-wise Interaction Heatmap", INT_FIG / f"residue_interaction_heatmap{suffix}.png",
         "Residue-wise protein-ligand interaction counts for all analysed ligands (PLIP).")

    # fingerprints
    counts = idf.groupby(["ligand", "interaction_type"]).size().unstack(fill_value=0)
    (counts > 0).astype(int).to_csv(INT_DIR / "ligand_interaction_fingerprints.csv")
    counts.to_csv(INT_DIR / "ligand_interaction_fingerprint.csv")

    # consensus interaction score
    cons = idf.groupby("ligand").agg(total_interactions=("interaction_type", "count"),
                                      unique_residues=("residue", "nunique"),
                                      interaction_types=("interaction_type", "nunique"))
    cons["consensus_score"] = cons.sum(axis=1)
    cons.sort_values("consensus_score", ascending=False).to_csv(INT_DIR / "ligand_consensus_interaction_score.csv")

    # per receptor and per receptor x interaction type
    for receptor, rdf in idf.groupby("receptor"):
        m = rdf.groupby(["ligand", "residue"]).size().unstack(fill_value=0)
        if m.empty:
            continue
        heat(m, f"Residue-wise Interaction Heatmap - {receptor}",
             INT_FIG / f"residue_interaction_heatmap_{receptor}.png",
             f"Residue-wise interaction heatmap for receptor {receptor}: PLIP interaction counts between each "
             f"ligand and protein residue.")
        heat(m[m.sum().sort_values(ascending=False).head(20).index],
             f"Top Residues Interaction Heatmap - {receptor}",
             INT_FIG / f"residue_interaction_heatmap_{receptor}_top20.png",
             f"Interaction heatmap of the 20 most frequently contacted residues of receptor {receptor}.")
        for itype, tdf in rdf.groupby("interaction_type"):
            tm = tdf.groupby(["ligand", "residue"]).size().unstack(fill_value=0)
            if tm.empty:
                continue
            tm = tm[tm.sum().sort_values(ascending=False).head(20).index]
            nice = itype.replace("_", " ")
            heat(tm, f"{nice.title()} Interaction Heatmap - {receptor}",
                 INT_FIG / f"residue_interaction_heatmap_{receptor}_{itype}.png",
                 f"Residue-wise {nice} interaction heatmap for receptor {receptor}, as identified by PLIP.")

    # PCA + k-means on interaction-type fingerprints (needs >=3 ligands and >=2 interaction types)
    fp = counts
    if fp.shape[0] >= 3 and fp.shape[1] >= 2:
        from matplotlib.patches import Ellipse
        from sklearn.cluster import KMeans
        from sklearn.decomposition import PCA
        from sklearn.preprocessing import StandardScaler

        X = StandardScaler().fit_transform(fp.values.astype(float))
        X_pca = PCA(n_components=2, random_state=42).fit_transform(X)
        k = min(3, fp.shape[0])
        labels = KMeans(n_clusters=k, random_state=42, n_init=10).fit_predict(X_pca)
        pca_df = pd.DataFrame(X_pca, columns=["PC1", "PC2"], index=fp.index)
        pca_df["cluster"] = labels
        pca_df.to_csv(INT_DIR / "interaction_pca_clusters.csv")
        n_clusters = pca_df["cluster"].nunique()

        colors = ["tab:red", "tab:blue", "tab:green", "tab:purple"]
        plt.figure(figsize=(8, 6))
        for cl in sorted(pca_df["cluster"].unique()):
            sub = pca_df[pca_df["cluster"] == cl]
            plt.scatter(sub["PC1"], sub["PC2"], label=f"Cluster {cl}", s=40, alpha=0.8, color=colors[cl % 4])
            if len(sub) > 2:
                vals, vecs = np.linalg.eigh(np.cov(sub[["PC1", "PC2"]].T))
                vals = np.clip(vals, 0, None)
                plt.gca().add_patch(Ellipse(xy=sub[["PC1", "PC2"]].mean(), width=2 * np.sqrt(vals[0]),
                                            height=2 * np.sqrt(vals[1]),
                                            angle=np.degrees(np.arctan2(*vecs[:, 1][::-1])),
                                            edgecolor=colors[cl % 4], facecolor="none", lw=2))
        plt.xlabel("PC1 (interaction pattern)")
        plt.ylabel("PC2 (interaction pattern)")
        plt.title("PCA Clustering of Ligands by Interaction Fingerprints")
        plt.legend()
        plt.tight_layout()
        f = INT_FIG / "interaction_pca_clustering.png"
        plt.savefig(f, dpi=300)
        plt.close()
        caption(f, f"PCA clustering of ligands based on PLIP interaction fingerprints. Clustering reveals "
                   f"{n_clusters} binding-mode groups characterized by different interaction patterns.")
    else:
        say("[INFO] PCA clustering skipped: needs at least 3 ligands and 2 interaction types "
            f"(have {fp.shape[0]} and {fp.shape[1]}).")
    say("[6/9] Interaction tables, heatmaps and PCA written")

# ----------------------------------------------------------------------------
# 8. ProLIF fingerprints (optional; RDKit based, ProLIF >= 2)
# ----------------------------------------------------------------------------
try:
    import prolif as plf
    from rdkit import Chem
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    prows, nfail = [], 0
    for rdir in sorted(p for p in TOP_DIR.iterdir() if p.is_dir()):
        rec_pdbqt = REC_DIR / f"{rdir.name}.pdbqt"
        if not rec_pdbqt.exists():
            continue
        rec_pdb = rdir / f"{rdir.name}.pdb"
        if not rec_pdb.exists():
            pdbqt_to_pdb(rec_pdbqt, rec_pdb)
        pmol = Chem.MolFromPDBFile(str(rec_pdb), removeHs=False)
        if pmol is None:
            continue
        prot = plf.Molecule.from_rdkit(pmol)
        for lig_pdb in sorted(rdir.glob("*_best.pdb")):
            name = lig_pdb.stem[: -len("_best")]
            try:
                lmol = Chem.MolFromPDBFile(str(lig_pdb), removeHs=False)
                fpr = plf.Fingerprint()
                fpr.run_from_iterable([plf.Molecule.from_rdkit(lmol)], prot, progress=False)
                tab = fpr.to_dataframe()
                for (_lig_res, prot_res, inter), val in tab.iloc[0].items():
                    if bool(val):
                        prows.append([rdir.name, name, inter, str(prot_res)])
            except Exception:  # noqa: BLE001
                nfail += 1
    if prows:
        pd.DataFrame(prows, columns=["receptor", "ligand", "interaction", "residue"]) \
            .to_csv(INT_DIR / "prolif_interactions.csv", index=False)
        say(f"[7/9] ProLIF: {len(prows)} interactions written ({nfail} ligand(s) skipped)")
    else:
        say(f"[7/9] ProLIF: no interactions written ({nfail} ligand(s) failed)")
except ImportError:
    say("[7/9] ProLIF not installed; skipped")
except Exception as e:  # noqa: BLE001
    say(f"[7/9] ProLIF skipped: {type(e).__name__}: {e}")

# ----------------------------------------------------------------------------
# 9. captions, Methods and Results text
# ----------------------------------------------------------------------------
with open(SUMMARY / "figure_captions.txt", "w", encoding="utf-8") as fh:
    fh.write("AUTO-GENERATED FIGURE CAPTIONS\n" + "=" * 50 + "\n\n")
    for i, (name, cap) in enumerate(CAPTIONS, start=1):
        fh.write(f"Figure {i}. {name}\n{cap}\n\n")

n_lig, n_rec = energy_matrix.shape
methods = f"""
Docking Protocol
Ligand docking was performed using AutoDock Vina against {n_rec} protein receptors. For each
ligand-receptor pair, the best binding pose was selected based on the lowest predicted binding
energy. Docking calculations were run in parallel (one Vina process per ligand) with resume
functionality enabled to ensure robustness.

Binding Energy Analysis
Docking scores were compiled into a ligand-receptor binding energy matrix representing the best
predicted binding energy (kcal/mol) for each ligand-receptor pair. Ligands were ranked per receptor
and combined by Borda count (equal and weighted), with bootstrap confidence intervals over
receptors. Heatmaps were restricted to the top-ranked ligands for interpretability.

Protein-Ligand Interaction Analysis
Protein-ligand interactions of the top {TOP_N} ligands were characterized using the Protein-Ligand
Interaction Profiler (PLIP). Interactions were classified into hydrogen bonds, hydrophobic
contacts, salt bridges, pi-stacking, pi-cation interactions, halogen bonds, water bridges and metal
complexes, and aggregated into residue-wise and interaction-type-specific matrices.

Interaction Fingerprints
Interaction fingerprints were constructed by counting each interaction type per ligand. These
provide a compact representation of binding modes beyond docking scores alone.

Dimensionality Reduction and Clustering
Principal component analysis was applied to standardized interaction fingerprints, followed by
k-means clustering in PCA space to group ligands with similar interaction profiles.
""".strip()
(SUMMARY / "methods_auto.txt").write_text(methods + "\n", encoding="utf-8")

clust = (f"The clustering analysis identified {n_clusters} ligand groups with characteristic interaction profiles."
         if n_clusters else "")
results = f"""
Docking Performance Overview
A total of {n_lig} ligands were docked against {n_rec} receptors.

Top-ranked Ligand Analysis
The top {TOP_N} ligands based on mean docking score were selected for detailed analysis.

Interaction Pattern Analysis
PLIP-based interaction profiling identified {', '.join(interaction_types) if interaction_types else 'no interaction types (PLIP did not run or found none)'}.

Interaction Fingerprint Clustering
{clust}
""".strip()
(SUMMARY / "results_analysis_auto.txt").write_text(results + "\n", encoding="utf-8")
say("[8/9] Captions, Methods and Results text written")
say(f"[9/9] DONE. Results in {RES}")
