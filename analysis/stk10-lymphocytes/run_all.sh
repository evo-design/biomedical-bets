#!/usr/bin/env bash
# Run the whole stk10-lymphocytes analysis from the repository root.
#   bash analysis/stk10-lymphocytes/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/stk10-lymphocytes/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 1 GB, seconds), so nothing is submitted to SLURM.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/stk10-lymphocytes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/02_ukb.py
    $PY $A/03_cohorts.py
    $PY $A/04_impc.py
    $PY $A/05_drugs.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py
$PY $A/07_fig1.py
$PY $A/08_fig2.py
