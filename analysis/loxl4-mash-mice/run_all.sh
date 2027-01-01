#!/usr/bin/env bash
# Run the whole loxl4-mash-mice analysis from the repository root.
#   bash analysis/loxl4-mash-mice/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/loxl4-mash-mice/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 04 run in one SLURM job (about 15 minutes, 48 GB for the single-cell step), submitted with sbatch --wait
# through run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/loxl4-mash-mice
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_loxl4-mash-mice_compute $A/run_step.sbatch \
      01_bulk_human.py 02_bulk_mouse.py 03_summarize.py 04_single_cell.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py && $PY 07_fig2.py)
