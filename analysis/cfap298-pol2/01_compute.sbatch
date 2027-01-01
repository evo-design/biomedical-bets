#!/bin/bash
#SBATCH --job-name=bb_cfap298-pol2_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/cfap298-pol2/01_compute.sbatch
# Runs step 01 (all computations; about 15 minutes, about 12 GB).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
cd analysis/cfap298-pol2
${BB_PYTHON:-python3} 01_compute.py
