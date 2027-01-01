#!/usr/bin/env bash
# Run the whole tmem60-tmem203 analysis from the repository root.
#   bash analysis/tmem60-tmem203/run_all.sh all       # downloads (cached), step 01 through SLURM, numbers.json, figures
#   bash analysis/tmem60-tmem203/run_all.sh figures   # numbers.json and figures from the existing results/
# Step 01 is submitted with sbatch --wait (about ten minutes, under 32 GB). Without SLURM, run it directly:
#   (cd analysis/tmem60-tmem203 && python3 01_compute.py)
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/tmem60-tmem203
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
$PY $A/02_numbers.py
$PY $A/03_fig1.py
