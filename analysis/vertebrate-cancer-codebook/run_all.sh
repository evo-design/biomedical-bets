#!/usr/bin/env bash
# Run the whole vertebrate-cancer-codebook analysis from the repository root.
#   bash analysis/vertebrate-cancer-codebook/run_all.sh all       # downloads (cached), checks, refits, numbers, figure
#   bash analysis/vertebrate-cancer-codebook/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step is light (about 2 minutes in total on one core, under 1 GB) and runs locally. BB_PYTHON chooses the Python
# interpreter (default python3; needs pandas, numpy, scipy, biopython, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/vertebrate-cancer-codebook
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_checks.py > /dev/null && $PY 02_pgls.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py)
