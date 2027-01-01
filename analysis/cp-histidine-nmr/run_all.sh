#!/usr/bin/env bash
# Run the whole cp-histidine-nmr analysis from the repository root.
#   bash analysis/cp-histidine-nmr/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/cp-histidine-nmr/run_all.sh figures   # numbers.json and figure from the existing results/
# Every step is light (one core, under 4 GB of memory); steps 1 and 2 stream about 1.3 GB of compressed files and take
# about ten minutes together. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/cp-histidine-nmr
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh files
    (cd $A && $PY 01_ukb.py)
    bash $A/fetch_data.sh rows
    (cd $A && $PY 02_read.py && $PY 03_pheweb.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null && $PY 05_fig1.py)
