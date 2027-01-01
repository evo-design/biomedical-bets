#!/usr/bin/env bash
# Run the whole igip-fibroblast-arrest analysis from the repository root.
#   bash analysis/igip-fibroblast-arrest/run_all.sh all       # downloads (cached), steps 1-2, numbers.json, figure
#   bash analysis/igip-fibroblast-arrest/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step is light (one core, under 2 GB, a few minutes, mostly reading spreadsheets), so there are no SLURM steps.
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, numpy, scipy, statsmodels, openpyxl, and
# matplotlib; xlrd is loaded from the wheel that fetch_data.sh downloads).
set -euo pipefail
stage="${1:-all}"
A=analysis/igip-fibroblast-arrest
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_rna_contrasts.py
    $PY $A/02_support.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py
$PY $A/04_fig1.py
