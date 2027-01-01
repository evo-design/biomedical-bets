#!/bin/bash
#SBATCH --job-name=bb_acsf3-atp-synthase_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/acsf3-atp-synthase/01_compute.sbatch
# Runs step 01 (all computations; about 2 minutes).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd analysis/acsf3-atp-synthase
${BB_PYTHON:-python3} 01_compute.py
