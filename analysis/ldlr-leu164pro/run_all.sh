#!/usr/bin/env bash
# Run the whole ldlr-leu164pro analysis from the repository root.
#   bash analysis/ldlr-leu164pro/run_all.sh all       # downloads (cached), ClinVar extraction, map scores, editing screens, numbers, figures
#   bash analysis/ldlr-leu164pro/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 2 GB); the ClinVar step streams the 0.46 GB variant summary once (2-3 minutes,
# mostly reading the file). BB_PYTHON chooses the interpreter (default python3; needs pandas, numpy, scipy, matplotlib,
# openpyxl).
set -euo pipefail
stage="${1:-all}"
A=analysis/ldlr-leu164pro
PY="${BB_PYTHON:-python3}"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_clinvar.py
    $PY $A/02_scores.py > /dev/null
    $PY $A/03_editing.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
$PY $A/06_fig2.py
