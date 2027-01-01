#!/usr/bin/env bash
# Run the whole vwa1-ibd analysis from the repository root.
#   bash analysis/vwa1-ibd/run_all.sh all       # downloads (cached), steps 01-03, numbers.json, figures
#   bash analysis/vwa1-ibd/run_all.sh figures   # numbers.json and the figures from the existing results/
# Steps 01-03 are light (one core, under 1 GB, about a minute each, mostly file reading), so they run in the
# calling shell rather than through SLURM. Set BB_PYTHON to choose the interpreter (default python3); it needs
# pandas, scipy, openpyxl and matplotlib, and tabix (htslib) for the downloads.
set -euo pipefail
stage="${1:-all}"
A=analysis/vwa1-ibd
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs "$A/results" "$A/figures"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    ( cd $A && "$PY" 01_coloc.py && "$PY" 02_instruments.py && "$PY" 03_zhu.py ) > data/logs/bb_vwa1-ibd_steps.log 2>&1 \
      || { tail -40 data/logs/bb_vwa1-ibd_steps.log >&2; exit 1; }
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
( cd $A && "$PY" 04_numbers.py && "$PY" 05_fig1.py && "$PY" 06_fig2.py )
