#!/usr/bin/env bash
# Run the whole alt-locus-zeros analysis from the repository root.
#   bash analysis/alt-locus-zeros/run_all.sh all       # downloads (cached), tables, alternate-locus tests, numbers, figure
#   bash analysis/alt-locus-zeros/run_all.sh figures   # numbers.json and the figure from existing results/
# Everything runs on one core in about two minutes and under 1 GB of memory. BB_PYTHON chooses the Python interpreter
# (default python3; needs pandas, scipy and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/alt-locus-zeros
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_tables.py && $PY 02_altloci.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py)
