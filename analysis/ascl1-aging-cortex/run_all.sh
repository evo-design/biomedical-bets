#!/usr/bin/env bash
# Run the whole ascl1-aging-cortex analysis from the repository root.
#   bash analysis/ascl1-aging-cortex/run_all.sh all       # inputs (cached), extraction and statistics (SLURM), numbers, figure
#   bash analysis/ascl1-aging-cortex/run_all.sh figures   # numbers.json and the figure from the existing results/
# The extraction and statistics step runs through sbatch --wait (a few minutes, 16 GB requested).
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, scipy, statsmodels, openpyxl, pyreadr,
# and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/ascl1-aging-cortex
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/02_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py && $PY 04_fig1.py)
