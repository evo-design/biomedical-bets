#!/usr/bin/env bash
# Run the whole paqr7-gly272arg analysis from the repository root.
#   bash analysis/paqr7-gly272arg/run_all.sh all       # inputs (cached), step 1, numbers.json, figure
#   bash analysis/paqr7-gly272arg/run_all.sh figures   # numbers.json and the figure from the existing results/
# Step 1 takes about a minute, mostly scanning the GWAS Catalog association table, and runs locally.
# BB_PYTHON chooses the Python interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/paqr7-gly272arg
PY="${BB_PYTHON:-python3}"
mkdir -p $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_gly272arg.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 02_numbers.py > /dev/null && $PY 03_fig1.py)
