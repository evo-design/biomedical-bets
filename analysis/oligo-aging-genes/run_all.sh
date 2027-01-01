#!/usr/bin/env bash
# Run the whole oligo-aging-genes analysis from the repository root.
#   bash analysis/oligo-aging-genes/run_all.sh all       # inputs (cached), statistics (SLURM), numbers, figure
#   bash analysis/oligo-aging-genes/run_all.sh figures   # numbers.json and the figure from the existing results/
# The statistics step (01_xim_pb.py, 02_stats.py) runs through sbatch --wait (about 5 minutes, 24 GB requested).
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/oligo-aging-genes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/02_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py && $PY 04_fig1.py)
