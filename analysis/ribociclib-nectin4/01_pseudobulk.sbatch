#!/bin/bash
#SBATCH --job-name=bb_ribociclib-nectin4_pseudobulk
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=3
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/ribociclib-nectin4/01_pseudobulk.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=1
${BB_PYTHON:-python3} analysis/ribociclib-nectin4/01_pseudobulk.py
