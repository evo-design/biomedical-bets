#!/usr/bin/env bash
# Run the whole factor-x-monocytes analysis from the repository root.
#   bash analysis/factor-x-monocytes/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/factor-x-monocytes/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Steps 01 to 04 run in one SLURM job (about 5 minutes, 32 GB), submitted with sbatch --wait through run_step.sbatch.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/factor-x-monocytes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_factor-x-monocytes_compute $A/run_step.sbatch 01_cells.py 02_zilionis.py 03_rcc.py \
      04_bulk.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
