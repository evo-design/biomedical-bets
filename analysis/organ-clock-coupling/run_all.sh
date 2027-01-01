#!/usr/bin/env bash
# Run the whole organ-clock-coupling analysis from the repository root.
#   bash analysis/organ-clock-coupling/run_all.sh all       # downloads (cached), compute job, numbers.json, figure
#   bash analysis/organ-clock-coupling/run_all.sh figures   # numbers.json and the figure from existing results/
# The compute steps (01-02) run as one SLURM job with sbatch --wait (8 cores, 64 GB, about 5 minutes); without SLURM,
# run 01_extract.py and 02_coupling.py in order from this folder instead. BB_PYTHON chooses the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/organ-clock-coupling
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
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py)
