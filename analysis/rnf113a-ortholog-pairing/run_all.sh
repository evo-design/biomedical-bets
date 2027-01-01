#!/usr/bin/env bash
# Run the whole rnf113a-ortholog-pairing analysis from the repository root.
#   bash analysis/rnf113a-ortholog-pairing/run_all.sh all       # downloads (cached), all steps, numbers, figure
#   bash analysis/rnf113a-ortholog-pairing/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step is light (minutes, under 8 GB of memory) and runs in the current shell. BB_PYTHON chooses the interpreter
# (pandas, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/rnf113a-ortholog-pairing
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    rm -rf $A/results
    $PY $A/01_orthology.py
    $PY $A/02_synteny.py
    $PY $A/03_screens.py
    $PY $A/04_sites.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
