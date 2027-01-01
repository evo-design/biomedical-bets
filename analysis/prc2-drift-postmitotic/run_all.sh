#!/usr/bin/env bash
# Run the whole prc2-drift-postmitotic analysis from the repository root.
#   bash analysis/prc2-drift-postmitotic/run_all.sh all       # downloads (cached), compute job, numbers.json, figure
#   bash analysis/prc2-drift-postmitotic/run_all.sh figures   # numbers.json and the figure from existing results/
# The compute steps (01-03) run as one SLURM job with sbatch --wait (4 cores, 64 GB, about 15 minutes); without SLURM,
# run 01_prep.py, 02_drift.py and 03_phylo.py in order from this folder instead. BB_PYTHON chooses the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/prc2-drift-postmitotic
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null && $PY 05_fig1.py)
