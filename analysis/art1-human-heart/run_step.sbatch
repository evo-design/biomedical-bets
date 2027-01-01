#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_art1-human-heart_compute analysis/art1-human-heart/run_step.sbatch 02_cm2019.py 03_gtex.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, scipy, and matplotlib, and blastn on PATH.
#SBATCH --job-name=bb_art1-human-heart
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "analysis/art1-human-heart/${step}"
done
