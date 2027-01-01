#!/usr/bin/env bash
# Run the whole slc6a19-allele-series analysis from the repository root.
#   bash analysis/slc6a19-allele-series/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/slc6a19-allele-series/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step runs in seconds on one core, so there are no SLURM steps. Set BB_PYTHON to choose the interpreter
# (default python3; needs numpy, pandas, scipy and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/slc6a19-allele-series
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_variants.py
    $PY $A/02_pools.py
    $PY $A/03_burden_linkage.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_numbers.py
$PY $A/09_fig1.py
$PY $A/10_fig2.py
