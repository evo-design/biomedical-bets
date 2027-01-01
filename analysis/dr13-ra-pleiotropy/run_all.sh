#!/usr/bin/env bash
# Run the whole dr13-ra-pleiotropy analysis from the repository root.
#   bash analysis/dr13-ra-pleiotropy/run_all.sh all       # downloads (cached), steps 1-4
#   bash analysis/dr13-ra-pleiotropy/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step is light (about 5 minutes in total on one core, under 2 GB), so nothing is sent to SLURM. BB_PYTHON
# chooses the interpreter (default python3; needs numpy, pandas, scipy and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/dr13-ra-pleiotropy
PY="${BB_PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    "$PY" -I $A/01_tags.py
    "$PY" -I $A/02_assoc.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
"$PY" -I $A/03_numbers.py
"$PY" -I $A/04_fig1.py
