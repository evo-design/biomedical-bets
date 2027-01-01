#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_22q11-blood-score_compute analysis/22q11-blood-score/run_step.sbatch 01_process.py 02_scan.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, pyarrow, openpyxl, scipy and matplotlib.
#SBATCH --job-name=bb_22q11-blood-score
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "analysis/22q11-blood-score/${step}"
done
