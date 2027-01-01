#!/usr/bin/env bash
# Run the whole citrate-glucose-split analysis from the repository root.
#   bash analysis/citrate-glucose-split/run_all.sh all       # downloads (cached), results/, numbers.json, figures
#   bash analysis/citrate-glucose-split/run_all.sh figures   # numbers.json and the figures from the existing results/
# Every step is light (about a minute in total, one core, under 2 GB; most of it is reading the supplementary
# workbook), so nothing is sent to SLURM. Set BB_PYTHON to choose the interpreter (default python3); it needs pandas,
# scipy, openpyxl and matplotlib, and tabix (htslib) for the downloads.
set -euo pipefail
stage="${1:-all}"
A=analysis/citrate-glucose-split
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "$A/results" "$A/figures"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    ( cd $A && "$PY" -I 01_compute.py > /dev/null )
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
( cd $A && "$PY" -I 02_numbers.py > /dev/null && "$PY" -I 03_fig1.py && "$PY" -I 04_fig2.py )
