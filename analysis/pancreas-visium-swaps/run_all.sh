#!/usr/bin/env bash
# Run the whole pancreas-visium-swaps analysis from the repository root.
#   bash analysis/pancreas-visium-swaps/run_all.sh all       # downloads (cached), every step, numbers.json, figure 1
#   bash analysis/pancreas-visium-swaps/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Every step is light (the first step reads 16 count matrices of about 5-22 MB each and takes under a minute on one core),
# so nothing is submitted to a cluster. Set BB_PYTHON to choose the interpreter (default python3; needs numpy, pandas,
# scipy, h5py, Pillow and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/pancreas-visium-swaps
PY="${BB_PYTHON:-python3}"
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh > /dev/null
    $PY $A/01_matrices.py > /dev/null
    $PY $A/02_mapping.py
    $PY $A/03_records.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
