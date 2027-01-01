#!/bin/bash
#SBATCH --job-name=bb_drug-knockdown-match_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/drug-knockdown-match/01_compute.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
${BB_PYTHON:-python3} analysis/drug-knockdown-match/01_compute.py
