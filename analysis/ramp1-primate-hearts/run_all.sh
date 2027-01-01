#!/usr/bin/env bash
# Run the whole ramp1-primate-hearts analysis from the repository root.
#   bash analysis/ramp1-primate-hearts/run_all.sh all       # downloads (cached), compute steps, numbers.json, figures
#   bash analysis/ramp1-primate-hearts/run_all.sh figures   # numbers.json and figures from the existing results/
# Steps 01 and 02 run in one SLURM job (about 15 minutes, 48 GB), submitted with sbatch --wait through run_step.sbatch.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/ramp1-primate-hearts
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL --job-name=bb_ramp1-primate-hearts_compute $A/run_step.sbatch 01_bulk.py 02_singlecell.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
