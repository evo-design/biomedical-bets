#!/usr/bin/env bash
# Run the whole factor-x-heart analysis from the repository root.
#   bash analysis/factor-x-heart/run_all.sh all       # downloads (cached), compute steps, numbers.json, figures 1 and 2
#   bash analysis/factor-x-heart/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 and 02 run in one SLURM job (about 30 minutes, 32 GB), submitted with sbatch --wait through run_step.sbatch.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/factor-x-heart
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_factor-x-heart_compute $A/run_step.sbatch 01_bulk.py 02_cells.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
$PY $A/05_fig2.py
