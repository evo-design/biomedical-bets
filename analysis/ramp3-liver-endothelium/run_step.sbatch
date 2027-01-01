#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_ramp3-liver-endothelium_compute analysis/ramp3-liver-endothelium/run_step.sbatch 01_bulk.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, h5py and matplotlib.
#SBATCH --job-name=bb_ramp3-liver-endothelium
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
cd analysis/ramp3-liver-endothelium
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "${step}"
done
