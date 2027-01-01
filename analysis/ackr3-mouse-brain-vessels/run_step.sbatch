#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_ackr3-mouse-brain-vessels_compute analysis/ackr3-mouse-brain-vessels/run_step.sbatch 02_sorted_ec.py
# Set BB_PYTHON to the interpreter of an environment with pandas, scipy, anndata, openpyxl, and matplotlib.
#SBATCH --job-name=bb_ackr3-mouse-brain-vessels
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
  ${BB_PYTHON:-python3} -u "analysis/ackr3-mouse-brain-vessels/${step}"
done
