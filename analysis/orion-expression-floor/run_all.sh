#!/usr/bin/env bash
# Run the whole orion-expression-floor analysis from the repository root.
#   bash analysis/orion-expression-floor/run_all.sh all       # downloads (cached), step 01 through SLURM, numbers, figure
#   bash analysis/orion-expression-floor/run_all.sh figures   # numbers.json and the figure from the existing results/
# The SLURM step is submitted with sbatch --wait. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/orion-expression-floor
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
