#!/usr/bin/env bash
# Run the whole pouch-ileum-copy analysis from the repository root.
#   bash analysis/pouch-ileum-copy/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/pouch-ileum-copy/run_all.sh figures   # composition tables, numbers.json and figures from results/
# The compute step (00_inputs.py, 01_merged.py, 02_deposits.py; about 45 min, 32 GB) is submitted with sbatch --wait.
# BB_PYTHON chooses the Python interpreter (default python3; pandas, scipy, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/pouch-ileum-copy
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
# 03 reads only results/cell_counts.tsv and results/rna_files.tsv (from the compute step) and the transcribed
# published values (seconds), so the figures stage needs no downloaded data
(cd $A && $PY 03_composition.py > /dev/null)
(cd $A && $PY 04_numbers.py > /dev/null)
(cd $A && $PY 05_fig1.py)
(cd $A && $PY 06_fig2.py)
