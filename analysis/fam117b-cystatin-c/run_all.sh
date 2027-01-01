#!/usr/bin/env bash
# Run the whole fam117b-cystatin-c analysis from the repository root.
#   bash analysis/fam117b-cystatin-c/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/fam117b-cystatin-c/run_all.sh figures   # numbers.json and the figures from the existing results/
# Every step runs on one core in under a minute and under 2 GB of memory (step 01 streams the 323 MB eQTLGen file).
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, numpy, scipy, openpyxl, matplotlib, pysam).
set -euo pipefail
stage="${1:-all}"
A=analysis/fam117b-cystatin-c
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_extract.py && $PY 02_analyze.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py && $PY 04_fig1.py && $PY 05_fig2.py)
