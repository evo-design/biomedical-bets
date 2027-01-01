#!/usr/bin/env bash
# Run the whole gck-arg63-gkrp analysis from the repository root.
#   bash analysis/gck-arg63-gkrp/run_all.sh all       # downloads (cached), ClinVar extraction, scores, structure, numbers, figures
#   bash analysis/gck-arg63-gkrp/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 1 GB); the ClinVar step streams the 0.46 GB variant summary once (1-2 minutes,
# mostly reading the file). BB_PYTHON chooses the interpreter (default python3; needs pandas, numpy, scipy, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/gck-arg63-gkrp
PY="${BB_PYTHON:-python3}"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_clinvar.py
    $PY $A/02_scores.py > /dev/null
    $PY $A/03_structure.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
$PY $A/06_fig2.py
