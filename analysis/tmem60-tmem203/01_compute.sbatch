#!/bin/bash
#SBATCH --job-name=bb_tmem60-tmem203_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/tmem60-tmem203/01_compute.sbatch
# Runs step 01 (all computations; about ten minutes).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd analysis/tmem60-tmem203
${BB_PYTHON:-python3} 01_compute.py
