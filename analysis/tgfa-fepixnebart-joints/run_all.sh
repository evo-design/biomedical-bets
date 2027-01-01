#!/usr/bin/env bash
# Run the whole tgfa-fepixnebart-joints analysis from the repository root.
#   bash analysis/tgfa-fepixnebart-joints/run_all.sh all       # downloads (cached), analysis, numbers, figures
#   bash analysis/tgfa-fepixnebart-joints/run_all.sh figures   # numbers.json and both figures from results/
# Every step takes seconds on one CPU (02_coloc.py about 30 s), so nothing is sent to a batch queue.
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, numpy, matplotlib, and pysam for downloads).
set -euo pipefail
stage="${1:-all}"
A=analysis/tgfa-fepixnebart-joints
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_ot_signs.py
    $PY $A/02_coloc.py > /dev/null
    $PY $A/03_trial.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
$PY $A/06_fig2.py
