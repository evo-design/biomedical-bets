#!/usr/bin/env bash
# Run the whole ccl24-human-macrophages analysis from the repository root.
#   bash analysis/ccl24-human-macrophages/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/ccl24-human-macrophages/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Steps 01 to 03 run in one SLURM job (about 15 minutes, 64 GB), submitted with sbatch --wait through run_step.sbatch.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/ccl24-human-macrophages
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_ccl24-human-macrophages_compute $A/run_step.sbatch 01_cells.py 02_ramachandran.py \
      03_bulk.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
