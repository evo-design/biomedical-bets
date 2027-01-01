#!/usr/bin/env bash
# Run the whole stress-gate-margin analysis from the repository root.
#   bash analysis/stress-gate-margin/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/stress-gate-margin/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 03 run in one SLURM job (about 1 minute with 8 cores and 64 GB), submitted with sbatch --wait through
# run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/stress-gate-margin
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/run_step.sbatch 01_expression.py 02_scores.py 03_cptac.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null && $PY 05_fig1.py && $PY 06_fig2.py)
