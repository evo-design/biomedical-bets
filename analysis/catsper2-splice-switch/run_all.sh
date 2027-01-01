#!/usr/bin/env bash
# Run the whole catsper2-splice-switch analysis from the repository root.
#   bash analysis/catsper2-splice-switch/run_all.sh all       # downloads (cached), steps 01 and 02, numbers, figure
#   bash analysis/catsper2-splice-switch/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step runs locally on one core in under a minute. BB_PYTHON chooses the interpreter (pandas, numpy, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/catsper2-splice-switch
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh > /dev/null
    (cd $A && $PY 01_variant.py > /dev/null && $PY 02_junctions.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py)
