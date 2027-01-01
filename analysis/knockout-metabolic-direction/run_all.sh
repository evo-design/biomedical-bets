#!/usr/bin/env bash
# Run the whole knockout-metabolic-direction analysis from the repository root.
#   bash analysis/knockout-metabolic-direction/run_all.sh all       # downloads (cached), rebuild, numbers, figure
#   bash analysis/knockout-metabolic-direction/run_all.sh figures   # numbers.json and the figure from existing results/
# The rebuild needs about one CPU-minute and 1.5 GB of memory (it reads 22 gene-burden files of about 186,000 rows
# each), so nothing is submitted to SLURM. Set BB_PYTHON to choose the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/knockout-metabolic-direction
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_rebuild.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 02_numbers.py > /dev/null && $PY 03_fig1.py)
