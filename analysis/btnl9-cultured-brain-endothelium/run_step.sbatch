#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_btnl9-cultured-brain-endothelium_compute analysis/btnl9-cultured-brain-endothelium/run_step.sbatch 03_sorted_ec.py
# Set BB_PYTHON to the interpreter of an environment with pandas, scipy, openpyxl, and matplotlib.
#SBATCH --job-name=bb_btnl9-cultured-brain-endothelium
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "analysis/btnl9-cultured-brain-endothelium/${step}"
done
