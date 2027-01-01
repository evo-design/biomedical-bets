#!/usr/bin/env bash
# Run the whole gypb-hba1c analysis from the repository root.
#   bash analysis/gypb-hba1c/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/gypb-hba1c/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step reads a few hundred summary-statistics rows and runs in seconds on one core, so there are no SLURM
# steps. fetch_data.sh reads rows by remote tabix (MVP, FinnGen, Pan-UK Biobank); the first run also downloads about
# 1.5 GB of MAGIC files and scans them once with zcat and awk (a few minutes); later runs reuse the cached rows.
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary.
set -euo pipefail
stage="${1:-all}"
A=analysis/gypb-hba1c
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_lookups.py
    $PY $A/02_tests.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_numbers.py
$PY $A/09_fig1.py
$PY $A/10_fig2.py
