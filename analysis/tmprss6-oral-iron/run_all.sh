#!/usr/bin/env bash
# Run the whole tmprss6-oral-iron analysis from the repository root.
#   bash analysis/tmprss6-oral-iron/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/tmprss6-oral-iron/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step runs in seconds on one core, so there are no SLURM steps. Set BB_PYTHON to choose the interpreter
# (default python3; needs numpy, pandas, scipy and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/tmprss6-oral-iron
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_extract.py
    $PY $A/02_power.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_numbers.py
$PY $A/09_fig1.py
