#!/usr/bin/env bash
# Run the whole ano1-human-liver analysis from the repository root.
#   bash analysis/ano1-human-liver/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/ano1-human-liver/run_all.sh figures   # numbers.json and the figure from the existing results/
# The single-cell step reads a 10 GB h5ad and is submitted to SLURM with sbatch --wait (03_sc.sbatch); elsewhere,
# run "cd analysis/ano1-human-liver && python3 03_sc.py" directly (about 1 minute, under 2 GB of memory).
# BB_PYTHON chooses the Python interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/ano1-human-liver
PY="${BB_PYTHON:-python3}"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_dev.py
    $PY $A/02_bulk.py
    sbatch --wait $A/03_sc.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
