#!/usr/bin/env bash
# Run the whole one-donor-heart analysis from the repository root.
#   bash analysis/one-donor-heart/run_all.sh all       # downloads (cached), extraction and summary, numbers, figures
#   bash analysis/one-donor-heart/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute step is submitted with sbatch --wait. BB_PYTHON chooses the Python interpreter (default python3);
# BB_JOB_NAME the SLURM job name of the compute step (default bb_one-donor-heart_extract).
set -euo pipefail
stage="${1:-all}"
A=analysis/one-donor-heart
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name="${BB_JOB_NAME:-bb_one-donor-heart_extract}" $A/01_extract.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py
$PY $A/04_fig1.py
$PY $A/05_fig2.py
