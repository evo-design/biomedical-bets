#!/usr/bin/env bash
# Run the whole ras-creatine-selection analysis from the repository root.
#   bash analysis/ras-creatine-selection/run_all.sh all       # downloads (cached), extraction (SLURM), tests, numbers.json, figure
#   bash analysis/ras-creatine-selection/run_all.sh figures   # numbers.json and the figure from the existing results/
# The extraction step is submitted with sbatch --wait (about 3 min, 1 CPU, 8 GB). Set BB_PYTHON to choose the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/ras-creatine-selection
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_extract.sbatch    # 01_extract_tcga.py, 02_extract_depmap.py -> DATA/.../intermediate/
    $PY $A/03_tcga.py > /dev/null
    $PY $A/04_depmap.py > /dev/null
    $PY $A/05_cptac.py > /dev/null
    $PY $A/06_trial.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/07_numbers.py > /dev/null
$PY $A/08_fig1.py
