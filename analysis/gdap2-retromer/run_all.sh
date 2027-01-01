#!/usr/bin/env bash
# Run the whole gdap2-retromer analysis from the repository root.
#   bash analysis/gdap2-retromer/run_all.sh all       # downloads (cached), compute steps on SLURM, numbers.json, figure
#   bash analysis/gdap2-retromer/run_all.sh figures   # numbers.json and the figure from the existing results/
# BB_PYTHON chooses the interpreter (default python3; needs pandas, numpy, scipy, openpyxl, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/gdap2-retromer
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh                                   # public inputs (cached)
    mkdir -p data/logs
    BB_PYTHON="$PY" sbatch --wait --export=ALL $A/run_step.sbatch   # steps 1-3: tables, knockout statistics, lysosome IPs
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/04_numbers.py
$PY -I $A/05_fig1.py
