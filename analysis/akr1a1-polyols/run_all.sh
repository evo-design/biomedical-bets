#!/usr/bin/env bash
# Run the whole akr1a1-polyols analysis from the repository root.
#   bash analysis/akr1a1-polyols/run_all.sh all       # downloads (cached; SLURM), steps 02-05 (SLURM), numbers.json, figures
#   bash analysis/akr1a1-polyols/run_all.sh figures   # numbers.json and figures from the existing results/
# SLURM steps are submitted with sbatch --wait. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/akr1a1-polyols
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    sbatch --wait --export=ALL $A/01_fetch.sbatch
    sbatch --wait --export=ALL $A/02_analysis.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py
$PY $A/07_fig1.py
$PY $A/08_fig2.py
