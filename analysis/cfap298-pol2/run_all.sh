#!/usr/bin/env bash
# Run the whole cfap298-pol2 analysis from the repository root.
#   bash analysis/cfap298-pol2/run_all.sh all       # downloads (cached), step 01 through SLURM, numbers.json, figures
#   bash analysis/cfap298-pol2/run_all.sh figures   # numbers.json and figures from the existing results/
# Step 01 is submitted with sbatch --wait (about 15 minutes, about 12 GB). Without SLURM, run it directly:
#   (cd analysis/cfap298-pol2 && python3 01_compute.py)
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/cfap298-pol2
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_compute.sbatch
    $PY $A/01b_line_overlap.py                     # Project Score lines shared with DepMap (seconds)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/02_numbers.py
$PY $A/03_fig1.py
