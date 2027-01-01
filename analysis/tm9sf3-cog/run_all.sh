#!/usr/bin/env bash
# Run the whole tm9sf3-cog analysis from the repository root.
#   bash analysis/tm9sf3-cog/run_all.sh all       # downloads (cached), step 01 through SLURM, numbers.json, figure
#   bash analysis/tm9sf3-cog/run_all.sh figures   # numbers.json and figure from the existing results/
# Step 01 is submitted with sbatch --wait. Without SLURM, run it directly:
#   (cd analysis/tm9sf3-cog && python3 01_compute.py)
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/tm9sf3-cog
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
