#!/bin/bash
#SBATCH --job-name=bb_nr2c2ap-elongator_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/nr2c2ap-elongator/01_compute.sbatch
# Runs step 01 (DepMap, Avana-only and Project Score co-essentiality, CCLE proteomics, HAP1 qGI, BioPlex; about
# 5 minutes, under 6 GB).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
cd analysis/nr2c2ap-elongator
${BB_PYTHON:-python3} 01_compute.py
