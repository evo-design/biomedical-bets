#!/usr/bin/env bash
# Run the whole aged-muscle-coa analysis from the repository root.
#   bash analysis/aged-muscle-coa/run_all.sh all       # download (cached), age models, numbers.json, figures
#   bash analysis/aged-muscle-coa/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 1 GB, about two minutes in total), so nothing is submitted to SLURM.
# BB_PYTHON chooses the interpreter (default python3; needs pandas, numpy, statsmodels, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/aged-muscle-coa
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh          # ST003188 mwTab (cached, checksummed)
    $PY $A/01_models.py            # per-organ age models, metabolite ranks, sample-order check, energy metabolites
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/02_numbers.py
$PY $A/03_fig1.py
$PY $A/04_fig2.py
