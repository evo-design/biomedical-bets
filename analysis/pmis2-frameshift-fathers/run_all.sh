#!/usr/bin/env bash
# Run the whole pmis2-frameshift-fathers analysis from the repository root.
#   bash analysis/pmis2-frameshift-fathers/run_all.sh all       # downloads (cached), steps 01 to 04, numbers, figure
#   bash analysis/pmis2-frameshift-fathers/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step runs locally on one core in under a minute. BB_PYTHON chooses the interpreter (pandas, scipy, pysam,
# matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/pmis2-frameshift-fathers
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh > /dev/null
    (cd $A && $PY 01_variant.py > /dev/null && $PY 02_trios.py > /dev/null && $PY 03_biobanks.py > /dev/null \
      && $PY 04_expression.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py)
