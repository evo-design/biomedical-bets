#!/usr/bin/env bash
# Run the whole nyeso1-atlas-blindspot analysis from the repository root.
#   bash analysis/nyeso1-atlas-blindspot/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/nyeso1-atlas-blindspot/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is single-core and needs under 1 GB of memory (about 15 minutes in all, mostly reading compressed tables),
# so no step is submitted to SLURM. BB_PYTHON chooses the Python interpreter (default python3); SAM_DUMP the sam-dump
# binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
A=analysis/nyeso1-atlas-blindspot
PY="${BB_PYTHON:-python3}"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_hpa.py
    $PY $A/02_geo_matrix.py
    $PY $A/03_reads.py
    $PY $A/04_identity.py
    $PY $A/05_cells.py
    $PY $A/06_gtex.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/07_numbers.py
$PY $A/08_fig1.py
$PY $A/09_fig2.py
