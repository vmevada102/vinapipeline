#!/usr/bin/env bash
# =============================================================================
# AutoDock Vina pipeline (command-line version of vina_gui.py)
#   1. parallel, resume-safe docking (one Vina process per ligand)
#   2. analysis      (scripts/vina_analysis.py)
#      + 2D interaction maps of every top complex (scripts/complex_2d_maps.py)
#   3. final ranking (scripts/analysis_pipeline.py)
#
# Usage (run from the folder that holds your ligands/, receptors/, config/):
#   conda activate vina_pipeline
#   bash /path/to/scripts/vina_pipeline.sh                   # asks the questions
#   bash /path/to/scripts/vina_pipeline.sh -l ligands -r receptors -c config -n 20 -j 8 -o .
# =============================================================================
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

LIGAND_DIR=""; RECEPTOR_DIR=""; CONFIG_DIR=""; TOP_N=""; JOBS=""; OUT_DIR=""
while getopts "l:r:c:n:j:o:h" opt; do
  case $opt in
    l) LIGAND_DIR=$OPTARG ;; r) RECEPTOR_DIR=$OPTARG ;; c) CONFIG_DIR=$OPTARG ;;
    n) TOP_N=$OPTARG ;;      j) JOBS=$OPTARG ;;         o) OUT_DIR=$OPTARG ;;
    h|*) sed -n '2,13p' "${BASH_SOURCE[0]}"; exit 0 ;;
  esac
done

echo "===================================================="
echo " AutoDock Vina pipeline"
echo "===================================================="
[ -z "$LIGAND_DIR"   ] && read -r -p "Ligand directory   [ligands]:   " LIGAND_DIR
[ -z "$RECEPTOR_DIR" ] && read -r -p "Receptor directory [receptors]: " RECEPTOR_DIR
[ -z "$CONFIG_DIR"   ] && read -r -p "Config directory   [config]:    " CONFIG_DIR
[ -z "$TOP_N"        ] && read -r -p "Top-N ligands for downstream analysis [20]: " TOP_N
[ -z "$OUT_DIR"      ] && read -r -p "Output folder (results/ is created inside) [.]: " OUT_DIR
LIGAND_DIR=${LIGAND_DIR:-ligands}; RECEPTOR_DIR=${RECEPTOR_DIR:-receptors}; CONFIG_DIR=${CONFIG_DIR:-config}
TOP_N=${TOP_N:-20}; OUT_DIR=${OUT_DIR:-.}
TOTAL_CPU=$(nproc 2>/dev/null || sysctl -n hw.ncpu)
JOBS=${JOBS:-$(( TOTAL_CPU > 2 ? TOTAL_CPU - 2 : 1 ))}

command -v vina   >/dev/null || { echo "ERROR: vina not found. Run: bash $SCRIPT_DIR/install_binaries.sh vina"; exit 1; }
command -v python >/dev/null || { echo "ERROR: python not found. Run: conda activate vina_pipeline"; exit 1; }
python -c "import pandas, seaborn, rdkit" 2>/dev/null || { echo "ERROR: Python packages missing. Run: conda activate vina_pipeline"; exit 1; }
for d in "$LIGAND_DIR" "$RECEPTOR_DIR" "$CONFIG_DIR"; do [ -d "$d" ] || { echo "ERROR: folder not found: $d"; exit 1; }; done

mkdir -p "$OUT_DIR/results/docking"
DOCK_DIR="$(cd "$OUT_DIR" && pwd)/results/docking"
echo "CPUs: $TOTAL_CPU   parallel jobs: $JOBS   output: $OUT_DIR/results"

# ---- docking (resume-safe: a pair is finished only when its log is non-empty) ----
dock_one() {
  local receptor="$1" ligand="$2"
  local rname lname cfg outdir log
  rname=$(basename "$receptor" .pdbqt); lname=$(basename "$ligand" .pdbqt)
  cfg="$CONFIG_DIR/${rname}_config.txt"; outdir="$DOCK_DIR/$rname"; log="$outdir/${lname}_log.txt"
  mkdir -p "$outdir"
  [ -f "$cfg" ] || return 0
  [ -s "$log" ] && return 0
  if vina --receptor "$receptor" --ligand "$ligand" --config "$cfg" --cpu 1 \
          --out "$outdir/${lname}_out.pdbqt.part" > "$log.part" 2>&1; then
    mv "$outdir/${lname}_out.pdbqt.part" "$outdir/${lname}_out.pdbqt"
    mv "$log.part" "$log"
  else
    mv "$log.part" "$outdir/${lname}_error.txt"; rm -f "$outdir/${lname}_out.pdbqt.part"
    echo "  [FAILED] $rname / $lname (see ${lname}_error.txt)"
  fi
}
export -f dock_one; export CONFIG_DIR DOCK_DIR

shopt -s nullglob
for receptor in "$RECEPTOR_DIR"/*.pdbqt; do
  rname=$(basename "$receptor" .pdbqt)
  if [ ! -f "$CONFIG_DIR/${rname}_config.txt" ]; then echo "Skipping $rname: no $CONFIG_DIR/${rname}_config.txt"; continue; fi
  echo "Docking receptor: $rname"
  printf '%s\0' "$LIGAND_DIR"/*.pdbqt | xargs -0 -P "$JOBS" -I{} bash -c 'dock_one "$1" "$2"' _ "$receptor" {}
done

# ---- analysis ----
python "$SCRIPT_DIR/vina_analysis.py" --out "$OUT_DIR" --receptors "$RECEPTOR_DIR" --top-n "$TOP_N" --jobs "$JOBS"
python "$SCRIPT_DIR/complex_2d_maps.py" --out "$OUT_DIR" || echo "[WARN] 2D interaction maps were not created (see messages above)"
( cd "$OUT_DIR" && python "$SCRIPT_DIR/analysis_pipeline.py" "$TOP_N" )

echo "===================================================="
echo " PIPELINE COMPLETED. Results: $OUT_DIR/results"
echo "===================================================="
