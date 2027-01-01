#!/bin/bash
#SBATCH --job-name=bb_znf638-ncoa5-dr5_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/znf638-ncoa5-dr5/01_compute.sbatch
# Runs step 01 (all computations; about 5 minutes).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
cd analysis/znf638-ncoa5-dr5
${BB_PYTHON:-python3} 01_compute.py
