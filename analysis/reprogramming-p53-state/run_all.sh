#!/usr/bin/env bash
# Run the whole reprogramming-p53-state analysis from the repository root.
#   bash analysis/reprogramming-p53-state/run_all.sh all       # downloads (cached), compute, numbers.json, figures
#   bash analysis/reprogramming-p53-state/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute step is light (about a minute, one core, under 2 GB), so it runs directly rather than through SLURM.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/reprogramming-p53-state
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_compute.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/02_numbers.py
$PY $A/03_figures.py
