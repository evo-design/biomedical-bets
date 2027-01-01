#!/usr/bin/env bash
# Run the whole agtr2-hernia-gestation analysis from the repository root.
#   bash analysis/agtr2-hernia-gestation/run_all.sh all       # downloads (cached), extraction, colocalization, numbers, figure
#   bash analysis/agtr2-hernia-gestation/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step reads small files (about 55 MB in total) and finishes in seconds on one core, so nothing is
# submitted to SLURM. Set BB_PYTHON to choose the interpreter; fetch_data.sh needs tabix (htslib) on PATH.
set -euo pipefail
stage="${1:-all}"
A=analysis/agtr2-hernia-gestation
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY -W ignore::UserWarning 01_extract.py > /dev/null && $PY 02_coloc.py > /dev/null \
      && $PY 02b_lookups.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py)
