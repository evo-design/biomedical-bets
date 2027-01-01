#!/usr/bin/env bash
# Run the whole thbs3-body-fat analysis from the repository root.
#   bash analysis/thbs3-body-fat/run_all.sh all       # downloads (cached), steps 1-3, numbers.json, figure
#   bash analysis/thbs3-body-fat/run_all.sh figures   # numbers.json and figure from the existing results/
# Every step reads small JSON files and runs in seconds on one core with under 2 GB of memory, so there are no SLURM
# steps. Set BB_PYTHON to choose the interpreter (default python3; needs numpy, pandas, scipy, openpyxl, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/thbs3-body-fat
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_burden.py
    $PY $A/02_variants.py
    $PY $A/03_stature.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/05_fig1.py
