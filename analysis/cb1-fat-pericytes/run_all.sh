#!/usr/bin/env bash
# Run the whole cb1-fat-pericytes analysis from the repository root.
#   bash analysis/cb1-fat-pericytes/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/cb1-fat-pericytes/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps (01-04) run in one SLURM job (sbatch --wait, about 10 minutes). BB_PYTHON chooses the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/cb1-fat-pericytes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
$PY $A/07_fig2.py
