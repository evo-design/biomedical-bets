#!/usr/bin/env bash
# Run the whole orcs-decimal-loss analysis from the repository root.
#   bash analysis/orcs-decimal-loss/run_all.sh all       # downloads (cached), steps 01-04 through SLURM, numbers.json, figures
#   bash analysis/orcs-decimal-loss/run_all.sh figures   # numbers.json and figures from the existing results/
# The SLURM step is submitted with sbatch --wait. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/orcs-decimal-loss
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
$PY -I $A/05_numbers.py
$PY -I $A/06_fig1.py
$PY -I $A/07_fig2.py
