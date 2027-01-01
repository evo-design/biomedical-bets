#!/usr/bin/env bash
# Run the whole vitamin-d-prescriptions analysis from the repository root.
#   bash analysis/vitamin-d-prescriptions/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/vitamin-d-prescriptions/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step runs in seconds on one core with well under 1 GB of memory, so there are no SLURM steps.
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, scipy, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/vitamin-d-prescriptions
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p $A/results
    (cd $A && $PY 01_extract.py && $PY 02_contrasts.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py && $PY 04_fig1.py)
