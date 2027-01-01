#!/bin/bash
#SBATCH --job-name=bb_alk7-adipocyte-address_extract
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=40G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Reduce the HPA single-cell cluster file and the Emont 2022 count matrix to compact matrices (01_extract.py).
# Submit from the repository root: sbatch --wait analysis/alk7-adipocyte-address/01_extract.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
${BB_PYTHON:-python3} analysis/alk7-adipocyte-address/01_extract.py
