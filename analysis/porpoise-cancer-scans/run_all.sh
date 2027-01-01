#!/usr/bin/env bash
# Run the whole porpoise-cancer-scans analysis from the repository root.
#   bash analysis/porpoise-cancer-scans/run_all.sh all       # downloads (cached), steps 01-02 through SLURM, numbers, figures
#   bash analysis/porpoise-cancer-scans/run_all.sh figures   # numbers.json and figures from the existing results/
# Steps 01 and 02 are submitted together with sbatch --wait (see 01_compute.sbatch for time and memory). Without
# SLURM, run them directly:
#   (cd analysis/porpoise-cancer-scans && python3 01_build.py && python3 02_scan.py)
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/porpoise-cancer-scans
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
$PY $A/03_numbers.py
$PY $A/04_fig1.py
