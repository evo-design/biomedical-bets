#!/usr/bin/env bash
# Run the cytoplasmic-ana-globulin analysis from the repository root.
#   bash analysis/cytoplasmic-ana-globulin/run_all.sh all       # downloads (cached), models, screen, numbers.json, figure
#   bash analysis/cytoplasmic-ana-globulin/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step is light (about two minutes in all, one core, well under 1 GB), so nothing is sent to SLURM.
# BB_PYTHON chooses the Python interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/cytoplasmic-ana-globulin
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_models.py > /dev/null
    $PY $A/01b_screen.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/02_numbers.py > /dev/null
$PY $A/03_fig1.py
