#!/usr/bin/env bash
# Run the whole iapp-insulin-aging analysis from the repository root.
#   bash analysis/iapp-insulin-aging/run_all.sh all       # downloads (cached), models, numbers.json, figures
#   bash analysis/iapp-insulin-aging/run_all.sh figures   # numbers.json and figures from the existing results/
# The single-cell atlas pseudobulk reads about 10 GB and runs as one SLURM job (sbatch --wait, about 5 minutes); the
# other steps take about 2 minutes and under 3 GB. BB_PYTHON chooses the Python interpreter (default python3; needs
# pandas, numpy, scipy, statsmodels, matplotlib, h5py, and openpyxl).
set -euo pipefail
stage="${1:-all}"
A=analysis/iapp-insulin-aging
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_gtex.py
    $PY $A/02_islet_bulk.py
    sbatch --wait --export=ALL $A/compute.sbatch
    $PY $A/04_humanislets.py
    $PY $A/05_atlas_models.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py
$PY $A/07_fig1.py
$PY $A/08_fig2.py
