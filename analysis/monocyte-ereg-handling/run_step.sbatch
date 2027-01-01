#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_monocyte-ereg-handling_compute analysis/monocyte-ereg-handling/run_step.sbatch 01_singlecell.py
# Set BB_PYTHON to the interpreter of an environment with pandas, scipy, h5py, pyarrow, and matplotlib.
#SBATCH --job-name=bb_monocyte-ereg-handling
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  # A step may carry arguments, for example "01_singlecell.py ts", so it is split on spaces.
  ${BB_PYTHON:-python3} -u analysis/monocyte-ereg-handling/${step}
done
