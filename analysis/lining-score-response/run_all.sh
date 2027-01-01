#!/usr/bin/env bash
# Run the whole lining-score-response analysis from the repository root.
#   bash analysis/lining-score-response/run_all.sh all       # downloads (cached), analysis, numbers, figure
#   bash analysis/lining-score-response/run_all.sh figures   # numbers.json and the figure from existing results/
# Everything runs on one core in under a minute and under 1 GB of memory. BB_PYTHON chooses the Python interpreter
# (default python3; needs pandas, scipy and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/lining-score-response
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_gse198520.py > /dev/null && $PY 02_external.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py)
