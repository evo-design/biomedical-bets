#!/usr/bin/env bash
# Run the whole cortex-aging-windows analysis from the repository root.
#   bash analysis/cortex-aging-windows/run_all.sh all       # inputs (cached), steps 01-02 through SLURM, numbers, figure
#   bash analysis/cortex-aging-windows/run_all.sh figures   # numbers.json and the figure from the existing results/
# The SLURM step (about 15 minutes on 4 cores, 64 GB) is submitted with sbatch --wait. Delete
# DATA/cortex-aging-windows/work to recompute the GTEx statistics, gene spans, and pseudobulks from scratch. Set
# BB_PYTHON to choose the interpreter (needs numpy, pandas, scipy, scikit-learn, anndata, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/cortex-aging-windows
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
