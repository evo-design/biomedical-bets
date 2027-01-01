#!/usr/bin/env bash
# Run the whole tmem39a-pigo analysis from the repository root.
#   bash analysis/tmem39a-pigo/run_all.sh all       # downloads (cached), step 01 through SLURM, numbers.json, figures
#   bash analysis/tmem39a-pigo/run_all.sh figures   # numbers.json and figures from the existing results/
# Step 01 is submitted with sbatch --wait. Without SLURM, run it directly:
#   (cd analysis/tmem39a-pigo && python3 01_compute.py)
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/tmem39a-pigo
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
$PY $A/04_fig2.py
