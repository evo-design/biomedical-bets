#!/usr/bin/env bash
# Run the whole csf-aptamer-hubs analysis from the repository root.
#   bash analysis/csf-aptamer-hubs/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/csf-aptamer-hubs/run_all.sh figures   # numbers.json and figure from the existing results/
# Every step is light (one core, under 4 GB of memory). The first download reads a few rows from each of 31 remote
# summary-statistics files and the 74 MB GWAS Catalog table; it takes about half an hour when the server is slow.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/csf-aptamer-hubs
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_specificity.py > /dev/null && $PY 02_hubs.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py)
