# 🧬 AutoDock Vina Master Pipeline

**Parallel Docking · Consensus Ranking · Interaction Fingerprints · Publication-Ready Analytics**

> Now with a **desktop GUI** (`vina_gui.py`) – no command-line prompts needed. See [Graphical interface](#-graphical-interface-gui).

---

## 📌 Overview

This repository provides a **fully automated, end-to-end molecular docking and post-docking analysis pipeline** built around **AutoDock Vina**. It can be driven either from the command line (Bash) or from the GUI.

Designed for:

- High-throughput virtual screening
- Drug repurposing studies
- Multi-target docking analysis
- Manuscript-ready computational workflows

It integrates **ligand preparation, docking, ranking, statistics, interaction profiling, optional CNN rescoring and visualization** into one reproducible workflow.

---

## 🚀 Key Features

### Docking
- AutoDock Vina–based docking, one ligand per CPU core
- Resume-safe execution (completed jobs are skipped)
- Multi-receptor support (one `<receptor>_config.txt` per receptor)

### Ranking & Scoring
- Best-pose energy extraction
- Z-score normalization across receptors
- Stability index (mean / SD)
- Borda rank aggregation, weighted consensus, bootstrapped confidence intervals
- Integrated final score (docking + interactions + stability) with tiers

### Visualization
- Ligand × receptor binding-energy and rank-matrix heatmaps
- Hierarchical clustering
- PCA, UMAP, t-SNE
- Interactive Plotly dashboards

### Interaction Analysis
- PLIP XML-based interaction profiling
- Residue-wise interaction frequency heatmaps (overall, per receptor, per interaction type)
- Interaction-type fingerprints and consensus interaction scores
- ProLIF fingerprints
- Optional LigPlot-style 2D interaction diagrams

### Statistics
- PERMANOVA (scikit-bio)
- Rank robustness and cluster validity metrics
- Bootstrapped confidence intervals

### Automation
- Auto-generated figure captions, **Methods** and **Results** text
- Headless / HPC-ready execution

### Optional extras
- **Ligand preparation** from SDF / MOL2 / PDB / SMILES to PDBQT (`Convert_ligand_files/`)
- **Gnina CNN rescoring** of docked poses (`final_parallel_screener_stable.py`)

---

## 📁 Repository Structure

```text
vinapipeline/
├── vina_gui.py                       # Desktop GUI (Tkinter)
├── vina_pipeline.sh                  # Main pipeline script (docking + analysis)
├── analysis_pipeline.py              # Integrated ranking, Excel + PDF report
├── final_parallel_screener_stable.py # Gnina CNN rescoring
├── vina_pipeline.yml / environment_v1.yml   # Conda environments
├── Convert_ligand_files/             # Ligand preparation (see its README)
├── samplefiles/                      # Ready-to-run test dataset
│   ├── ligands/  receptors/  config/
└── v2_02-05-2026/                    # Earlier v2 scripts
```

Expected layout of a **project** (inputs you provide, results the pipeline creates):

```text
project/
├── ligands/                 # Ligand PDBQT files
├── receptors/               # Receptor PDBQT files
├── config/
│   └── <receptor_name>_config.txt    # Vina config, one per receptor
└── results/                 # Created automatically
    ├── docking/<receptor>/  # Vina logs and poses
    ├── top_N/<receptor>/    # Top-N poses and complexes
    ├── interactions/        # PLIP / ProLIF output and figures
    ├── summary/             # Scores, rankings, figures, Methods/Results text
    └── final_ranking/       # Integrated ranking CSV, Excel, PDF, Figure1-6
```

---

## ⚙️ Installation

The pipeline is designed to run inside a dedicated Conda environment.

**0. Download the repository**
```bash
git clone https://github.com/vmevada102/vinapipeline.git
cd vinapipeline
```

**1. Create the Conda environment**
```bash
conda create --name vina_pipeline python=3.10
conda activate vina_pipeline

conda env update --name vina_pipeline --file environment_v1.yml --prune
conda env update --name vina_pipeline --file vina_pipeline.yml --prune
conda install -c conda-forge python-kaleido
conda install -c conda-forge numpy swig boost-cpp libboost sphinx sphinx_rtd_theme
```

**1b. Download the gnina binary** (needed only for the optional Gnina rescoring step)
```bash
wget https://github.com/vmevada102/vinapipeline/releases/download/v1.0/gnina
chmod +x gnina
```
Run this inside your project folder (the folder you run the pipeline or GUI from), so the file ends up as `./gnina`. Check it with `./gnina --version`. The binary is Linux x86_64 and is hosted on the [v1.0 release page](https://github.com/vmevada102/vinapipeline/releases/tag/v1.0).

**2. Install PLIP** (required for interaction analysis)
```bash
sudo apt install -y plip
# or
pip install plip
```

**3. Install AutoDock Vina**
```bash
pip install vina
sudo apt install autodock-vina
```
The GUI needs the `vina` **executable** on your `PATH` (or set its path in the GUI).

**4. GNU Parallel** (only for the Bash script; the GUI does not need it)
```bash
sudo apt install -y parallel
```

**5. Tkinter** (only for the GUI). Conda Python already includes it. With a system Python on Linux:
```bash
sudo apt install python3-tk
```

---

## 🖥️ Graphical Interface (GUI)

`vina_gui.py` is a Tkinter front-end (standard library only) that replaces the interactive prompts of `vina_pipeline.sh`.

```bash
conda activate vina_pipeline
python vina_gui.py
```

| Tab | What it does |
|---|---|
| **1 Setup** | Choose project, ligand, receptor and config folders, an optional **Output folder** (where `results/` is written; blank = project folder), the Vina executable and Python interpreter. A live table shows receptors, config status and docking progress. **Check environment** reports missing tools and packages. |
| **2 Run pipeline** | Set Top-N and parallel jobs; tick stages: **Docking**, **Analysis** (the code embedded in `vina_pipeline.sh`), **Integrated ranking** (`analysis_pipeline.py`). Progress bar, ETA, Stop button. |
| **3 Configs** | Edit exhaustiveness, `num_modes`, grid centre and size per receptor; copy values to all receptors. Other keys in the file are preserved. |
| **4 Ligand prep** | Add SDF/MOL2/PDB/SMILES files and convert them to PDBQT. |
| **5 Gnina rescoring** | Optional CNN rescoring with chosen receptor, cutoffs and timeout. |
| **6 Results** | Browse `results/`: CSVs as tables, PNG figures, text reports; PDF/XLSX open externally. |

Behaviour notes:

- Docking runs natively with N parallel workers (1 CPU per Vina job).
- **Resume-safe:** a ligand/receptor pair counts as done only when its Vina log is complete. Failed jobs are written to `<ligand>_error.txt` and retried on the next run. Stop leaves no half-finished logs.
- The analysis stage extracts the Python block from `vina_pipeline.sh` at run time, so updating the repository needs no GUI change.
- Settings are remembered in `~/.vina_pipeline_gui.json`.

---

## ▶️ Running from the command line

```bash
conda activate vina_pipeline
bash vina_pipeline.sh
```

The script asks for the ligand, receptor and config folders and the number of top-ranked ligands (Top-N) to carry into heatmaps, interaction profiling and complex generation. Docking is resume-safe, so re-running continues where it stopped.

For the ranking step on its own (after docking and interaction analysis):
```bash
python analysis_pipeline.py        # optional argument: Top-N, e.g. python analysis_pipeline.py 20
```

---

## 🧪 Example Test Data

A small, ready-to-run dataset is in `samplefiles/` (ligands, receptors, config). Use it to verify your installation; it completes within minutes on standard hardware. In the GUI, set the project folder to a copy of `samplefiles/`.

---

## 🧫 Ligand Preparation (optional)

`Convert_ligand_files/ligand_prepare_advanced.py` converts SDF, multi-SDF, MOL, MOL2, PDB, SMILES (SMI/TXT/CSV) into docking-ready PDBQT files with RDKit conformer generation, MMFF94 minimization and Meeko, in parallel. Input files go in `input/`, PDBQT output in `ligands/`. See `Convert_ligand_files/README.md` for details.

---

## 🤖 Gnina CNN Rescoring (optional)

`final_parallel_screener_stable.py` rescoring of docked poses with [gnina](https://github.com/gnina/gnina). Download the `gnina` binary from the [v1.0 release](https://github.com/vmevada102/vinapipeline/releases/tag/v1.0) as shown in step 1b of Installation and keep it in the project folder as `./gnina` (or give its path in the GUI). Defaults: Vina cutoff −7.0 kcal/mol, CNN score cutoff 0.9, 60 s timeout per ligand. Output goes to `results/ml_results/<receptor>/`.

---

## 📊 Analyses Performed

**Docking**
- Best binding pose extraction
- Per-receptor and consensus energy ranking

**Statistics**
- Z-score normalization, stability index, Borda rank aggregation
- PERMANOVA, cluster validation, bootstrapped confidence intervals

**Interaction analysis**
- PLIP residue-level profiling
- ProLIF interaction fingerprints
- Consensus interaction scoring

**Multivariate analysis**
- PCA, UMAP and t-SNE

---

## 🏆 Integrated Ranking (`analysis_pipeline.py`)

Combines three components, each normalized to 0–1:

| Component | Source |
|---|---|
| Docking score | Vina binding affinity |
| Interaction score | PLIP-derived interactions (H-bonds, salt bridges, π-interactions, hydrophobic contacts) |
| Stability score | Consistency of the score across receptors |

**Final Score = 0.5 × Docking + 0.3 × Interaction + 0.2 × Stability**

| Tier | Final score | Meaning |
|---|---|---|
| Tier 1 | > 0.75 | High-confidence binders |
| Tier 2 | 0.50 – 0.75 | Moderate candidates |
| Tier 3 | < 0.50 | Weak binders |

**Inputs** (from earlier stages):
```text
results/
├── summary/vina_best_scores.csv                 # ligand, receptor, energy
└── interactions/plip_interactions_all.csv       # optional but recommended
```

**Outputs** (in `results/final_ranking/`):
- `final_integrated_ranking.csv`: complete ranked ligand list with tiers
- `final_report.xlsx`: Excel report
- `Docking_Report.pdf`: PDF report
- `figures/Figure1.png` – `Figure6.png`: 300 DPI figures (docking vs interaction, top-ligand rankings, binding-energy heatmap, …)

---

## 📦 Outputs Summary

- CSV files of docking scores, rankings and consensus statistics
- Heatmaps and clustering figures (300 DPI)
- Interaction frequency and fingerprint matrices
- Top-N poses and protein–ligand complexes
- Excel and PDF final reports
- Auto-generated Methods and Results text

---

## 🔁 Reproducibility and Best Practices

- Fully scripted, no manual intervention required
- Conda-pinned environment
- Resume-safe execution
- Headless server and HPC compatibility
- Transparent statistical methodology

---

## 🎯 Intended Use

- Virtual screening campaigns
- Drug repurposing studies
- Binding mode comparison
- Manuscript and report generation

Docking scores are predictions. Treat top-ranked ligands as candidates for experimental or further computational validation (e.g., molecular dynamics), not as confirmed binders.

---

## 📚 Citation

If you use this pipeline, please cite:

- Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking. *Journal of Computational Chemistry*, 2010.
- Schake P, et al. PLIP 2025. *Nucleic Acids Research*.
- Tange O. GNU Parallel 2025. Zenodo.
- If used: McNutt AT, et al. GNINA. *Journal of Cheminformatics*.
