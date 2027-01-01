#!/usr/bin/env bash
# Run the whole rat-margin-caveats analysis from the repository root.
#   bash analysis/rat-margin-caveats/run_all.sh all       # downloads (cached), ChEMBL query, document reading, margins, numbers, figure
#   bash analysis/rat-margin-caveats/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step finishes in under a minute on one core (the ChEMBL query reads a few thousand indexed rows of the 30 GB
# SQLite file), so nothing is submitted to SLURM. Set BB_PYTHON to choose the interpreter; pdftotext (poppler) must
# be on PATH.
set -euo pipefail
stage="${1:-all}"
A=analysis/rat-margin-caveats
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_chembl_gaps.py > /dev/null && $PY 02_documents.py > /dev/null && $PY 03_margins.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null && $PY 05_fig1.py)
