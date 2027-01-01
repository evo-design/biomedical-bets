#!/usr/bin/env bash
# Run the whole catheter-arm-fatty-acids analysis from the repository root.
#   bash analysis/catheter-arm-fatty-acids/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/catheter-arm-fatty-acids/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 1 GB, about two minutes in total), so nothing is submitted to SLURM.
# BB_PYTHON chooses the interpreter (default python3; needs pandas, scipy, statsmodels, matplotlib, openpyxl).
set -euo pipefail
stage="${1:-all}"
A=analysis/catheter-arm-fatty-acids
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh             # ST000763 mwTab and the Coursen et al. 2024 supplement (cached, checksummed)
    $PY $A/01_deposit.py              # design crosstab, FFA(20:1) contrasts, 16 species, whole-deposit scan
    $PY $A/02_coursen.py              # fold changes read from the supplement's cohort tables
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py
$PY $A/04_fig1.py
$PY $A/05_fig2.py
