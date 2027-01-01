#!/usr/bin/env bash
# Run the whole age-protein-directions analysis from the repository root.
#   bash analysis/age-protein-directions/run_all.sh all       # downloads (cached), steps 1-3, numbers.json, figure
#   bash analysis/age-protein-directions/run_all.sh figures   # numbers.json and the figure from the existing results/
# Step 1 scans the Open Targets colocalisation table (about 12 GB) and runs through SLURM (sbatch --wait; a few
# minutes on 2 cores, 24 GB). Steps 2-5 run in under a minute on one core. Set BB_PYTHON to choose the interpreter
# (default python3; needs pandas, pyarrow, scipy, openpyxl, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/age-protein-directions
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_extract_ot.sbatch
    $PY $A/02_tally.py
    $PY $A/03_cao.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/05_fig1.py
