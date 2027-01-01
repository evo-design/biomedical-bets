#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_itga10-brain-vessels_compute analysis/itga10-brain-vessels/run_step.sbatch 02_sorted_ec.py
# Set BB_PYTHON to the interpreter of an environment with pandas, scipy, anndata, openpyxl, and matplotlib.
#SBATCH --job-name=bb_itga10-brain-vessels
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
  ${BB_PYTHON:-python3} -u "analysis/itga10-brain-vessels/${step}"
done
