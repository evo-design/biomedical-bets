#!/usr/bin/env bash
# Run the whole csf3r-carrier-neutrophils analysis from the repository root.
#   bash analysis/csf3r-carrier-neutrophils/run_all.sh all       # downloads (cached), extraction, numbers, figure
#   bash analysis/csf3r-carrier-neutrophils/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step finishes in about a minute on one core (the extraction streams seven gene-burden files and keeps the rows
# for nine genes), so nothing is submitted to SLURM. Set BB_PYTHON to choose the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/csf3r-carrier-neutrophils
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_extract.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 02_numbers.py > /dev/null && $PY 03_fig1.py)
