#!/usr/bin/env bash
# Run the whole fmo3-age-rise analysis from the repository root.
#   bash analysis/fmo3-age-rise/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/fmo3-age-rise/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps (compute.sbatch: 4 CPUs, 72 GB, about an hour) are submitted as one SLURM job with sbatch --wait;
# inside a SLURM job they run directly. Set BB_PYTHON to choose the interpreter (default python3; needs pandas, numpy,
# scipy, statsmodels, h5py, pyarrow, openpyxl, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/fmo3-age-rise
export BB_PYTHON="${BB_PYTHON:-$(command -v python3)}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    if [ -n "${SLURM_JOB_ID:-}" ]; then
      bash $A/compute.sbatch
    else
      sbatch --wait --export=ALL $A/compute.sbatch
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/11_numbers.py
$PY $A/12_fig1.py
$PY $A/13_fig2.py
$PY $A/14_fig3.py
$PY $A/15_fig4.py
