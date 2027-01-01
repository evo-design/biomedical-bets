#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait analysis/stress-gate-margin/run_step.sbatch 01_expression.py 02_scores.py 03_cptac.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, pyarrow, scipy and matplotlib.
#SBATCH --job-name=bb_stress-gate-margin_compute
# The partition names are specific to our cluster; change them for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
cd analysis/stress-gate-margin
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "${step}"
done
