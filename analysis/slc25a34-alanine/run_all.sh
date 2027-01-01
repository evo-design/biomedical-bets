#!/usr/bin/env bash
# Run the whole slc25a34-alanine analysis from the repository root.
#   bash analysis/slc25a34-alanine/run_all.sh all       # downloads (cached), steps 01-04, numbers.json, figures
#   bash analysis/slc25a34-alanine/run_all.sh figures   # numbers.json and the figures from the existing results/
# Every step runs on one core in a few minutes (step 01 reads 249 compressed files, about 6 minutes; step 03 runs
# MAFFT, about 2 minutes), so no SLURM job is needed. Set BB_PYTHON to choose the interpreter (default python3); it needs
# pandas, numpy, scipy, biopython and matplotlib, and mafft (next to the interpreter or on PATH) for step 03.
set -euo pipefail
stage="${1:-all}"
A=analysis/slc25a34-alanine
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "$A/results" "$A/figures"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    ( cd $A && "$PY" 01_burden.py && "$PY" 02_variants.py && "$PY" 03_structure.py && "$PY" 04_expression.py )
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
( cd $A && "$PY" 05_numbers.py > /dev/null && "$PY" 06_fig1.py && "$PY" 07_fig2.py )
