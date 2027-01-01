#!/usr/bin/env bash
# Run the whole herc1-papss analysis from the repository root.
#   bash analysis/herc1-papss/run_all.sh all       # downloads (cached), steps 1-2, numbers.json, figure
#   bash analysis/herc1-papss/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step is light (one core, under 1 GB, a few minutes in all), so nothing is sent to SLURM.
# BB_PYTHON chooses the interpreter (default python3; needs pandas, openpyxl, scipy and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/herc1-papss
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh                 # public inputs (cached)
    $PY -I $A/01_tables.py                # four supplementary sheets of the source study to TSV
    $PY -I $A/02_compute.py               # all result tables (look-ups, tryptic overlap, frequencies, height)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/03_numbers.py
$PY -I $A/04_fig1.py
