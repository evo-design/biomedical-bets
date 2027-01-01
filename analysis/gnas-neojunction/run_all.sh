#!/usr/bin/env bash
# Run the gnas-neojunction analysis from the repository root.
#   bash analysis/gnas-neojunction/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/gnas-neojunction/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 1 GB, the slowest about two minutes for reading three GENCODE files), so all
# steps run in this shell; no cluster job is needed. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/gnas-neojunction
export BB_PYTHON="${BB_PYTHON:-python3}"
export POLARS_MAX_THREADS="${POLARS_MAX_THREADS:-2}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_fetch_snaptron.py)
    (cd $A && $PY 02_tables.py)
    (cd $A && $PY 03_usage.py)
    (cd $A && $PY 04_paired_controls.py)
    (cd $A && $PY 05_identity.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 06_numbers.py)
(cd $A && $PY 07_fig1.py)
(cd $A && $PY 08_fig2.py)
