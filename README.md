# 🧬 AutoDock Vina Pipeline

**Parallel Docking · Consensus Ranking · Interaction Fingerprints · Publication-Ready Analytics**

A complete, automated workflow for molecular docking with **AutoDock Vina 1.2.5**: it docks many ligands against many receptors in parallel, ranks them by consensus, profiles protein–ligand interactions, and writes figures, tables, an Excel/PDF report and draft Methods/Results text. It runs from a **desktop GUI** or from the **command line**, and uses **one conda environment**.

---

## 📌 Overview

Built for:

- high-throughput virtual screening
- drug repurposing studies
- multi-target docking analysis
- manuscript-ready computational workflows

---

## 🚀 Features

### Docking
- AutoDock Vina 1.2.5, one process per ligand (`--cpu 1`) with N ligands in parallel
- Multi-receptor support, one config file (grid box) per receptor
- Resume-safe: finished ligand/receptor pairs are skipped when you run again
- Failed jobs are logged to `_error.txt` and do not stop the run
- Stop button in the GUI

### Automatic grid box (cavity detection)
- `scripts/auto_config.py` writes `<receptor>_config.txt` for you: **fpocket** cavity detection (default), a box around a known ligand, around chosen residues, or the whole protein (blind docking)
- GUI: *Configs* tab → **Detect cavity (fpocket)**

### Receptor preparation
- `scripts/receptor_prepare.py` turns PDB/mmCIF files into docking-ready receptor PDBQT: keeps one model and one alternate location, removes water, ligands and ions (optional keep), converts modified residues (MSE → MET, …), adds hydrogens for your pH, Gasteiger charges
- Works for proteins and DNA/RNA; saves removed co-crystal ligands so you can use them to define the grid box
- GUI: *Receptor prep* tab

### Ligand preparation
- SMILES (CSV) → 3D structure → lowest-energy conformer → PDBQT (RDKit + Meeko)
- Reads Excel-saved CSV files (UTF-8 BOM)

### Ranking and scoring
- Best-pose energy per ligand/receptor
- Rank matrix, Borda rank aggregation, weighted consensus score
- Bootstrap confidence intervals of the consensus
- Integrated final score (docking 50 %, interactions 30 %, stability 20 %) with Tier 1/2/3 classes

### Interaction analysis
- Best poses and protein–ligand complexes extracted automatically
- **PLIP** interaction profiling (hydrogen bonds, hydrophobic, π-stacking, π-cation, salt bridges, halogen bonds)
- **ProLIF** interaction fingerprints
- **2D interaction maps** (LigPlot-style) of every top-N complex for every receptor: ligand structure in the centre, contacting residues around it, coloured lines by interaction type with distances
- Residue-wise interaction heatmaps per receptor and per interaction type
- Interaction fingerprints, consensus interaction score, PCA + k-means clustering of ligands

### Visualization and reports
- Top-N binding-energy heatmap and rank heatmap
- Figures 1–6 for the integrated ranking
- Excel workbook (`final_report.xlsx`) and PDF (`Docking_Report.pdf`)
- Auto-generated figure captions, **Methods** and **Results** text

### Optional: gnina CNN rescoring
- Rescoring of docked poses with gnina (CPU is enough)
- Classifies likely actives with Vina-score and CNN-score cutoffs (default −7.0 and 0.9)
- Writes `All_Results.csv`, `High_Confidence.csv`, classification and consensus plots, and a manuscript-style report

---

## 📁 Repository layout

```text
vinapipeline/
├── vina_gui.py               # desktop GUI (start here)
├── environment.yml           # the ONE conda environment for everything
├── README.md
├── scripts/
│   ├── vina_pipeline.sh      # command-line version of the whole pipeline
│   ├── vina_analysis.py      # rankings, heatmaps, poses, PLIP, ProLIF, Methods/Results text
│   ├── complex_2d_maps.py    # 2D interaction map (LigPlot-style) of every top complex
│   ├── analysis_pipeline.py  # integrated ranking, Excel + PDF report
│   ├── receptor_prepare.py   # PDB/mmCIF -> clean, protonated receptor PDBQT (protein or DNA/RNA)
│   ├── auto_config.py        # finds the binding cavity and writes the grid-box config files
│   ├── ligand_prepare.py     # SMILES CSV -> PDBQT
│   ├── gnina_rescoring.py    # optional gnina rescoring
│   └── install_binaries.sh   # installs Vina 1.2.5 (and optionally gnina)
└── sample_files/             # ready-to-run example
    ├── receptors/            # <receptor>.pdbqt
    ├── ligands/              # ligand .pdbqt files
    ├── config/               # <receptor>_config.txt (grid box)
    └── ligand_input/         # example SMILES CSV
```

---

## ⚙️ Installation (once)

Requires [Miniforge / Miniconda](https://github.com/conda-forge/miniforge) on Linux or macOS. On Windows use **WSL2** (Ubuntu) and follow the Linux steps.

```bash
git clone https://github.com/vmevada102/vinapipeline.git
cd vinapipeline

conda env create -f environment.yml        # all Python packages (pandas, RDKit, Meeko, PLIP, ProLIF, ...)
conda activate vina_pipeline
bash scripts/install_binaries.sh vina      # AutoDock Vina 1.2.5 into the environment
```

Optional, for gnina rescoring (Linux x86_64 only, about 300 MB, runs on CPU):

```bash
bash scripts/install_binaries.sh gnina
```

If the download fails (firewall, slow network), download the file named `gnina` (v1.1) from the [gnina releases page](https://github.com/gnina/gnina/releases) in a browser and run:

```bash
GNINA_FILE=/path/to/gnina bash scripts/install_binaries.sh gnina
```

Check the installation:

```bash
which python        # must point inside .../envs/vina_pipeline/...
vina --version      # AutoDock Vina 1.2.5
```

> **Always run `conda activate vina_pipeline` first.** Using any other Python is the cause of `No module named 'pandas'` and similar errors. Never `pip install` packages into this environment.

---

## ▶️ Usage

### GUI

```bash
conda activate vina_pipeline
python vina_gui.py
```

Work through the tabs from left to right:

1. **Setup:** choose the project folder (default `sample_files`) and an output folder. Press **Check environment**.
2. **Ligand prep:** SMILES / SDF / MOL2 files → ligand PDBQT.
3. **Receptor prep:** PDB / mmCIF files → receptor PDBQT (see below).
4. **Config / grid box:** edit the box, or detect the cavity automatically.
5. **Run pipeline:** select the stages (docking, analysis, integrated ranking), set Top-N and parallel jobs, press **Run**.
6. **Gnina scoring:** optional rescoring.
7. **Results:** browse tables and figures.

### Command line

```bash
conda activate vina_pipeline
bash scripts/vina_pipeline.sh \
     -l sample_files/ligands -r sample_files/receptors -c sample_files/config \
     -n 10 -j 2 -o my_results
```

| Flag | Meaning |
|---|---|
| `-l` | folder with ligand `.pdbqt` files |
| `-r` | folder with receptor `.pdbqt` files |
| `-c` | folder with `<receptor>_config.txt` files |
| `-n` | Top-N ligands for the heatmaps and poses |
| `-j` | number of ligands docked in parallel |
| `-o` | output folder |

Missing flags are asked for interactively. Run the same command again to resume.

### Receptors from PDB files

Put the PDB/mmCIF files in `receptor_input/` and run

```bash
python scripts/receptor_prepare.py -i receptor_input -o receptors
python scripts/receptor_prepare.py -i receptor_input -o receptors --chains A --ph 7.0 --keep-metals --overwrite
```

| Option | Meaning |
|---|---|
| `--chains A,B` | keep only these chains (default: all) |
| `--ph 7.4` | pH used to add hydrogens |
| `--keep-metals` | keep Zn, Mg, Mn, Fe, Ca … ions |
| `--keep-hetero` | keep all ligands and cofactors as part of the receptor |
| `--keep-water` | keep water (not recommended) |
| `--overwrite` | replace existing `.pdbqt` files |

Output: `receptors/<name>.pdbqt`, plus `receptor_extras/<name>_H.pdb` (protonated structure) and `receptor_extras/<name>_ligand_<RES>.pdb` (co-crystal ligands that were removed). Missing atoms or residues in the PDB are not rebuilt; check the structure first if it has gaps near the binding site. Check the printed summary (chains, residues, what was removed) before docking.

### Grid box / config files: automatic

Instead of typing the box by hand, let the script find the cavity (fpocket, installed by `environment.yml`):

```bash
python scripts/auto_config.py --receptors receptors --config config            # best fpocket cavity
python scripts/auto_config.py --receptors receptors --config config --all-pockets   # + top 5 cavities in config/pockets/
python scripts/auto_config.py --receptors receptors --config config --pocket 2 --overwrite
python scripts/auto_config.py --receptors receptors --config config --mode ligand --ligand native_ligand.pdb --only 1err
python scripts/auto_config.py --receptors receptors --config config --mode residues --residues A:377,A:346,A:350
python scripts/auto_config.py --receptors receptors --config config --mode blind    # whole protein, exhaustiveness 32
```

| Mode | Use when |
|---|---|
| `pocket` (default) | the site is unknown; takes the fpocket-ranked cavity (`--pocket N` for another) |
| `ligand` | you have a co-crystal or reference ligand (most reliable) |
| `residues` | you know the active-site residues |
| `blind` | no information at all; slow, use high exhaustiveness |

Existing config files are kept unless you add `--overwrite`. A summary is written to `config/auto_config_summary.csv`. The best-ranked cavity is not always the functional site (check the printed druggability and volume, and compare with the literature); for a known site prefer `ligand` or `residues`.

### Your own data

| Input | Format |
|---|---|
| Receptors | `receptors/<name>.pdbqt` (prepared, protonated) |
| Config | `config/<name>_config.txt` with the grid box: `center_x/y/z`, `size_x/y/z`, `exhaustiveness`, `num_modes` |
| Ligands | `ligands/*.pdbqt`, or make them from SMILES (below) |

Config and receptor names must match (`1err.pdbqt` ↔ `1err_config.txt`). The receptor path is taken from the receptors folder, so `receptor =` inside the config is overridden.

**Ligands from SMILES:** put CSV files with a SMILES column (and an optional name column) in `input/`, then

```bash
python scripts/ligand_prepare.py -i input -o ligands --yes
```

(or use the *Ligand prep* tab). Example: `sample_files/ligand_input/sample_smiles.csv`.

### 2D interaction maps

Created automatically after the analysis step (CLI and GUI). To redo them only:

```bash
python scripts/complex_2d_maps.py --out my_results
```

### gnina rescoring (optional)

```bash
python scripts/gnina_rescoring.py 1err --receptors sample_files/receptors --out my_results \
       --vina-cutoff -7.0 --cnn-cutoff 0.9
```

or use the *gnina* tab of the GUI. Run docking first; gnina rescored results are written per receptor.

---

## 📤 Output

```text
<output folder>/results/
├── docking/<receptor>/        # <ligand>_out.pdbqt and <ligand>_log.txt
├── summary/                   # score tables, consensus and bootstrap rankings,
│   │                          # methods_auto.txt, results_analysis_auto.txt
│   └── figures/               # energy and rank heatmaps + captions
├── top_N/<receptor>/          # best poses and protein–ligand complexes
├── interactions/              # PLIP and ProLIF tables, fingerprints, PCA clusters
│   └── figures/               # residue interaction heatmaps
├── maps_2d/<receptor>/        # <ligand>_2D_map.png/.svg for each top-N complex + overview sheet
├── final_ranking/             # final_integrated_ranking.csv, final_report.xlsx,
│   └── figures/               # Docking_Report.pdf, Figure1–6
└── ml_results/<receptor>/     # gnina: All_Results.csv, High_Confidence.csv, plots
```

---

## 🛠 Troubleshooting

| Message | Fix |
|---|---|
| `No module named 'pandas'` (or numpy, rdkit, meeko, `scipy._ckdtree`) | Wrong Python. `conda activate vina_pipeline`, then start again. If it persists: `conda env remove -n vina_pipeline` and recreate from `environment.yml`. |
| `vina: command not found` | `bash scripts/install_binaries.sh vina` with the environment active. |
| Warning about Vina 1.1.x | conda's `autodock-vina` package is the old 2011 version. Run the same install script. |
| gnina not found / download fails | `bash scripts/install_binaries.sh gnina`, or use `GNINA_FILE=` / `GNINA_URL=` as shown above. |
| A receptor shows 0 ligands docked | Check that `config/<receptor>_config.txt` exists and names match. Look for `_error.txt` in the docking folder. |
| Few or no interaction plots | PLIP needs reasonable poses; check `results/interactions/plip_interactions_all.csv`. PCA/clustering needs at least 3 ligands. |

---

## ✅ Tested

Linux, Vina 1.2.5, gnina 1.1: docking, analysis, PLIP, ProLIF, Excel/PDF report, gnina rescoring, ligand preparation, GUI and command line. Not tested: GUI on Windows/macOS natively, GPU gnina.

---

## 📚 Citation

If you use this pipeline, please cite the tools it builds on:

- Trott O, Olson AJ. AutoDock Vina. *J Comput Chem* 2010;31:455–461.
- Eberhardt J, et al. AutoDock Vina 1.2.0. *J Chem Inf Model* 2021;61:3891–3898.
- Adasme MF, et al. PLIP 2021. *Nucleic Acids Res* 2021;49:W530–W534.
- Bouysset C, Fiorucci S. ProLIF. *J Cheminform* 2021;13:72.
- McNutt AT, et al. GNINA 1.0. *J Cheminform* 2021;13:43.
- RDKit, Meeko, Open Babel, scikit-learn, pandas, matplotlib, seaborn.

## 👤 Author

Department of Biosciences, Veer Narmad South Gujarat University (VNSGU), Surat.
Issues and suggestions: use the repository's Issues page.
