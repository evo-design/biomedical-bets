#!/usr/bin/env bash
# Run the whole ninj1-small-proteins analysis from the repository root.
#   bash analysis/ninj1-small-proteins/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/ninj1-small-proteins/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step runs on one core with less than 2 GB of memory in a few minutes, so there are no SLURM steps.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/ninj1-small-proteins
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
cd "$(dirname "$0")/../.."
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p $A/results
    (cd $A && $PY 01_tables.py)
    (cd $A && $PY 02_size.py)
    (cd $A && $PY 03_affinity.py)
    (cd $A && $PY 04_ukbppp.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py)
(cd $A && $PY 06_fig1.py)
(cd $A && $PY 07_fig2.py)
