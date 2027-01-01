#!/usr/bin/env bash
# Run the whole alzheimer-twin-arrays analysis from the repository root.
#   bash analysis/alzheimer-twin-arrays/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/alzheimer-twin-arrays/run_all.sh figures   # numbers.json and figures from the existing results/
# Steps 1 and 3 (about 1 GB of memory, 15 minutes) run as one SLURM job with sbatch --wait; steps 2 and 4 are light.
# BB_PYTHON chooses the Python interpreter (default python3; needs pandas, numpy, scikit-learn, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/alzheimer-twin-arrays
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/compute.sbatch
    $PY $A/02_papers.py
    $PY $A/04_ssc_header.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
$PY $A/07_fig2.py
