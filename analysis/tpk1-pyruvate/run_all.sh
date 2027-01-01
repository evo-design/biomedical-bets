#!/usr/bin/env bash
# Run the whole tpk1-pyruvate analysis from the repository root.
#   bash analysis/tpk1-pyruvate/run_all.sh all       # downloads (cached), steps 01-03, numbers.json, figures
#   bash analysis/tpk1-pyruvate/run_all.sh figures   # numbers.json and the figures from the existing results/
# Every step runs on one core: step 01 reads the Open Targets parquet files one at a time (1.5 to 15 minutes, I/O bound, under
# 1 GB of memory; 01_ot.sbatch runs the same step through SLURM if preferred), step 03 streams the eQTLGen file (under
# a minute), and the rest take seconds. Set BB_PYTHON to choose the interpreter (default python3); it needs pandas,
# pyarrow, scipy and matplotlib, and tabix for the downloads.
set -euo pipefail
stage="${1:-all}"
A=analysis/tpk1-pyruvate
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "$A/results" "$A/figures"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    ( cd $A && "$PY" 01_ot.py && "$PY" 02_gwas.py > /dev/null && "$PY" 03_expression.py > /dev/null )
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
( cd $A && "$PY" 04_numbers.py > /dev/null && "$PY" 05_fig1.py && "$PY" 06_fig2.py )
