#!/usr/bin/env bash
# Run the whole alzheimer-array-sex-labels analysis from the repository root.
#   bash analysis/alzheimer-array-sex-labels/run_all.sh all       # downloads (cached), calls and re-runs, numbers.json, figure
#   bash analysis/alzheimer-array-sex-labels/run_all.sh figures   # numbers.json and figure from existing results/
# The compute step is light (about 5 minutes on one core, under 3 GB) and runs locally. BB_PYTHON chooses the Python
# interpreter (default python3; pandas, numpy, scipy, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/alzheimer-array-sex-labels
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_calls.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 02_numbers.py > /dev/null && $PY 03_fig1.py)
