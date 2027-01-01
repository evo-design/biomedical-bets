#!/bin/bash
#SBATCH --job-name=bb_one-donor-heart_extract
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=7
#SBATCH --mem=64G
#SBATCH --time=4:00:00
#SBATCH --output=data/logs/%x_%j.log
# Streams the raw counts of the seven CELLxGENE files (one process each), then summarises them.
# Submit from the repository root: sbatch analysis/one-donor-heart/01_extract.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
${BB_PYTHON:-python3} analysis/one-donor-heart/01_extract.py 7
${BB_PYTHON:-python3} analysis/one-donor-heart/02_summarize.py
