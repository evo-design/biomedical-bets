#!/usr/bin/env bash
# Run the whole mediator-knockdown-isgs analysis from the repository root.
#   bash analysis/mediator-knockdown-isgs/run_all.sh all       # downloads (cached), every step, numbers, figures
#   bash analysis/mediator-knockdown-isgs/run_all.sh figures   # numbers.json and figures from the existing results/
# 03 runs in the calling shell (about a minute, one core, under 2 GB). Steps 01 and 02 read 6.4 GB of tables and run
# in one SLURM job (compute.sbatch) submitted with sbatch --wait.
# BB_PYTHON   Python with pandas, numpy, scipy, pyarrow, anndata, matplotlib (default python3)
set -euo pipefail
stage="${1:-all}"
A=analysis/mediator-knockdown-isgs
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON -I"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/03_k562_gwps.py
    sbatch --wait --export=ALL $A/compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/10_numbers.py
$PY $A/11_fig1.py
$PY $A/12_fig2.py
