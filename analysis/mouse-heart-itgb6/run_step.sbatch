#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_mouse-heart-itgb6_compute analysis/mouse-heart-itgb6/run_step.sbatch 01_gtex_recount3.py
# Memory and time can be raised per step with sbatch --mem/--time on the command line.
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas and matplotlib.
#SBATCH --job-name=bb_mouse-heart-itgb6
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "analysis/mouse-heart-itgb6/${step}"
done
