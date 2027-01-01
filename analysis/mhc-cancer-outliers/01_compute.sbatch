#!/bin/bash
#SBATCH --job-name=bb_mhc-cancer-outliers_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/mhc-cancer-outliers/01_compute.sbatch
# Step 01 reads the TOGA tables of 126 assemblies (a few minutes, mostly reading files); step 02 fits the models and
# the leave-one-out refits (a few minutes, under 2 GB).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd analysis/mhc-cancer-outliers
${BB_PYTHON:-python3} 01_dupfrac.py
${BB_PYTHON:-python3} 02_models.py
