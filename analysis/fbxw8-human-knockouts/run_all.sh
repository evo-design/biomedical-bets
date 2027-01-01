#!/usr/bin/env bash
# Run the whole fbxw8-human-knockouts analysis from the repository root.
#   bash analysis/fbxw8-human-knockouts/run_all.sh all       # downloads (cached), steps 01 and 02, numbers.json, figure 1
#   bash analysis/fbxw8-human-knockouts/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Every step takes seconds and runs locally. Set BB_PYTHON to an interpreter with numpy, pandas, scipy, and matplotlib.
set -euo pipefail
stage="${1:-all}"
A=analysis/fbxw8-human-knockouts
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh > /dev/null
    $PY $A/01_homozygotes.py > /dev/null
    $PY $A/02_mouse_and_burden.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_numbers.py > /dev/null
$PY $A/09_fig1.py
