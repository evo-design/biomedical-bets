#!/usr/bin/env bash
# Run the whole cbs-primate-kidney analysis from the repository root.
#   bash analysis/cbs-primate-kidney/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/cbs-primate-kidney/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Every step is light (one core, under 3 GB of memory; about 4 minutes in total, mostly reading files), so nothing is
# submitted to a cluster. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/cbs-primate-kidney
PY="${BB_PYTHON:-python3}"
mkdir -p $A/results
case "$stage" in
  all)
    $PY $A/00_orthologs.py check
    bash $A/fetch_data.sh
    $PY $A/01_atlas.py
    $PY $A/02_bulk.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
