#!/usr/bin/env bash
# Run the whole heart-interferon-cohorts analysis from the repository root.
#   bash analysis/heart-interferon-cohorts/run_all.sh all       # downloads (cached), compute steps, numbers.json, figures
#   bash analysis/heart-interferon-cohorts/run_all.sh figures   # numbers.json and both figures from the existing results/
# With 'all', steps 01 to 05 run in one SLURM job (a few minutes, 2 GB), submitted with sbatch --wait through
# run_step.sbatch.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/heart-interferon-cohorts
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    # one SLURM job for every step after the downloads (the shared login node is too loaded for the permutations)
    sbatch --wait --job-name=bb_heart-interferon-cohorts_compute $A/run_step.sbatch \
      01_scores.py 02_meta.py 03_numbers.py 04_fig1.py 05_fig2.py > /dev/null
    ;;
  figures)
    $PY $A/03_numbers.py > /dev/null
    $PY $A/04_fig1.py
    $PY $A/05_fig2.py
    ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
