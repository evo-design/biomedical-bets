#!/usr/bin/env bash
# Run the csf-coupling-genetics analysis from the repository root.
#   bash analysis/csf-coupling-genetics/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/csf-coupling-genetics/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 2 GB, about 5 minutes in total, mostly reading Excel workbooks), so nothing is
# submitted to SLURM. Set BB_PYTHON to choose the interpreter (default python3; needs pandas, scipy, statsmodels,
# openpyxl and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/csf-coupling-genetics
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_pqtl_coupling.py)
    (cd $A && $PY 02_ms_decode.py)
    (cd $A && $PY 03_brain_classes.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null)
(cd $A && $PY 05_fig1.py)
(cd $A && $PY 06_fig2.py)
