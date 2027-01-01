#!/bin/bash
#SBATCH --job-name=bb_myl7-heart-rate_ldcond
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/myl7-heart-rate/02_ld_cond.sbatch
# Extracts the UK Biobank LD submatrix (02) and runs the conditional, mediation and colocalisation tests (03).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
${BB_PYTHON:-python3} analysis/myl7-heart-rate/02_ld_extract.py
${BB_PYTHON:-python3} analysis/myl7-heart-rate/03_cond_coloc.py
