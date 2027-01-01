#!/usr/bin/env bash
# Run the whole hsd1-mouse-potency analysis from the repository root.
#   bash analysis/hsd1-mouse-potency/run_all.sh all       # downloads (cached), extraction and analysis, numbers.json, figure
#   bash analysis/hsd1-mouse-potency/run_all.sh figures   # numbers.json and the figure from the existing results/
# The extraction and analysis step reads the 5.7 GB BindingDB table and the 30 GB ChEMBL SQLite file and is submitted
# to SLURM with sbatch --wait (01_extract.sbatch); elsewhere run
#   (cd analysis/hsd1-mouse-potency && python3 01_extract.py && python3 02_analyze.py)
# directly (about 10 minutes, under 16 GB of memory). BB_PYTHON chooses the Python interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/hsd1-mouse-potency
PY="${BB_PYTHON:-python3}"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_extract.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py)
