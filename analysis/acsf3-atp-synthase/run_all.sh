#!/usr/bin/env bash
# Run the whole acsf3-atp-synthase analysis from the repository root.
#   bash analysis/acsf3-atp-synthase/run_all.sh all       # downloads (cached), step 01 through SLURM, numbers.json, figures
#   bash analysis/acsf3-atp-synthase/run_all.sh figures   # numbers.json and figures from the existing results/
# Step 01 is submitted with sbatch --wait (about 30 s of compute, 0.5 GB). Without SLURM, run it directly:
#   (cd analysis/acsf3-atp-synthase && python3 01_compute.py)
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/acsf3-atp-synthase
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
