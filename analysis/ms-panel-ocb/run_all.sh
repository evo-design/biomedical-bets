#!/usr/bin/env bash
# Run the whole ms-panel-ocb analysis from the repository root.
#   bash analysis/ms-panel-ocb/run_all.sh all       # downloads (cached), parsing, the classifier step, numbers.json, figure 1
#   bash analysis/ms-panel-ocb/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Every step is light (each under a minute on one core and under 300 MB of memory), so nothing is sent to a batch
# queue. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/ms-panel-ocb
export BB_PYTHON="${BB_PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_parse.py
    $PY $A/02_classifier.py > data/logs/ms-panel-ocb_02_classifier.log
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
