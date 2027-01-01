#!/usr/bin/env bash
# Run the whole pouch-sulfate-transporter analysis from the repository root.
#   bash analysis/pouch-sulfate-transporter/run_all.sh all       # downloads (cached), compute steps, numbers.json, figures
#   bash analysis/pouch-sulfate-transporter/run_all.sh figures   # numbers.json and the figures from the existing results/
# Steps 01 (bulk, about 2 minutes, 1 GB) and 02 (single-cell, about 20 minutes on 4 CPUs, under 16 GB) run in one
# SLURM job, submitted with sbatch --wait through run_step.sbatch. Set BB_PYTHON to choose the interpreter (default
# python3); it needs numpy, pandas, scipy, statsmodels and matplotlib.
set -euo pipefail
stage="${1:-all}"
A=analysis/pouch-sulfate-transporter
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name="${SBATCH_JOB_NAME:-bb_pouch-sulfate-transporter_compute}" $A/run_step.sbatch 01_bulk.py 02_singlecell.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
$PY $A/05_fig2.py
