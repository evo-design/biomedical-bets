#!/usr/bin/env bash
# Run the whole natural-skip-screen analysis from the repository root.
#   bash analysis/natural-skip-screen/run_all.sh all       # downloads (cached), every compute step, numbers.json, figures
#   bash analysis/natural-skip-screen/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps run as one SLURM job (sbatch --wait). Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/natural-skip-screen
export BB_PYTHON="${BB_PYTHON:-python3}"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_natural-skip-screen_compute $A/run_step.sbatch compute.sh
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$BB_PYTHON $A/06_numbers.py
$BB_PYTHON $A/07_figures.py
