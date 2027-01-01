#!/usr/bin/env bash
# Run the whole ckap2l-platelet-volume analysis from the repository root.
#   bash analysis/ckap2l-platelet-volume/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/ckap2l-platelet-volume/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step runs in seconds on one core, so there are no SLURM steps. Set BB_PYTHON to choose the interpreter
# (default python3; needs numpy, scipy and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/ckap2l-platelet-volume
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_burden.py
    $PY $A/02_allelic_series.py
    $PY $A/03_missense.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
