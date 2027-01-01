#!/usr/bin/env bash
# Run the whole loh-allele-sensor analysis from the repository root.
#   bash analysis/loh-allele-sensor/run_all.sh all       # downloads (cached), compute job, numbers.json, figures
#   bash analysis/loh-allele-sensor/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps (gene table, per-gene fits, decision step) run in one SLURM job submitted with sbatch --wait.
# Set BB_PYTHON to choose the interpreter (default python3); it needs pandas, scipy, pyreadr and matplotlib.
set -euo pipefail
stage="${1:-all}"
A=analysis/loh-allele-sensor
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/02_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py && $PY 05_fig1.py && $PY 06_fig2.py)
