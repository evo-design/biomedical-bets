#!/usr/bin/env bash
# Run the whole onek1k-unspliced-pools analysis from the repository root.
#   bash analysis/onek1k-unspliced-pools/run_all.sh all       # inputs (cached), steps 01-02 through SLURM, numbers, figures
#   bash analysis/onek1k-unspliced-pools/run_all.sh figures   # numbers.json and figures from the existing results/
# The SLURM step (about seven minutes, 48 GB requested) is submitted with sbatch --wait. Set BB_PYTHON to choose the
# interpreter (needs numpy, pandas, pyarrow, scipy, h5py, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/onek1k-unspliced-pools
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
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
$PY $A/05_fig2.py
$PY $A/06_figS1.py
