#!/usr/bin/env bash
# Run the whole triploid-embryo-alu analysis from the repository root.
#   bash analysis/triploid-embryo-alu/run_all.sh all       # downloads (cached), compute job, numbers.json, figure
#   bash analysis/triploid-embryo-alu/run_all.sh figures   # numbers.json and the figure from existing results/
# The compute steps (01-03) run as one SLURM job with sbatch --wait (2 cores, 16 GB, a few minutes); without SLURM,
# run the three scripts in order from this folder instead. BB_PYTHON chooses the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/triploid-embryo-alu
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_compute.sbatch
    (cd $A && $PY 04_series.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py)
