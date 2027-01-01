#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_factor-x-monocytes_compute analysis/factor-x-monocytes/run_step.sbatch 01_cells.py
# Set BB_PYTHON to the interpreter of an environment with pandas, scipy, h5py, and matplotlib.
#SBATCH --job-name=bb_factor-x-monocytes
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
# A step may carry arguments in the same quoted word, for example "01_cells.py hs_heart_cardiomyopathy".
for step in "$@"; do
  echo "== ${step}"
  read -r script args <<< "$step"
  # shellcheck disable=SC2086
  ${BB_PYTHON:-python3} -u "analysis/factor-x-monocytes/${script}" ${args}
done
