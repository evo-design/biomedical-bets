#!/usr/bin/env bash
# Run the cln3-lysosome-folds analysis from the repository root.
#   bash analysis/cln3-lysosome-folds/run_all.sh all       # downloads (cached), recomputation, numbers.json, figure
#   bash analysis/cln3-lysosome-folds/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step takes seconds on one core, so nothing goes through SLURM.
# Set BB_PYTHON to choose the interpreter (default python3; needs numpy, scipy, pandas, openpyxl, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/cln3-lysosome-folds
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh                 # article PDF, XML, source-data workbook, figure, Crossref, Zenodo (cached)
    (cd $A && $PY 01_audit.py > /dev/null) # folds, P values, FDR scan, quoted sentences, record checks -> results/
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 02_numbers.py > /dev/null)
(cd $A && $PY 03_fig1.py)
