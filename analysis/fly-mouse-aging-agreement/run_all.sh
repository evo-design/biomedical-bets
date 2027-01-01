#!/usr/bin/env bash
# Run the whole fly-mouse-aging-agreement analysis from the repository root.
#   bash analysis/fly-mouse-aging-agreement/run_all.sh all       # inputs (cached), statistics (SLURM), numbers, figure
#   bash analysis/fly-mouse-aging-agreement/run_all.sh figures   # numbers.json and the figure from the existing results/
# The statistics step (01_xim_pb.py, 01_fly_pb.py, 01_orthologs.py, 02_stats.py) runs through sbatch --wait (about 2 minutes, 64 GB requested).
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/fly-mouse-aging-agreement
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
