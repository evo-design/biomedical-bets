#!/bin/bash
#SBATCH --job-name=bb_gat1-human-liver_sc
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --output=data/logs/%x_%j.log
# Reads five CELLxGENE liver h5ads (one of them 10 GB) and writes the single-cell tables.
# Submit from the repository root: sbatch analysis/gat1-human-liver/03_sc.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd analysis/gat1-human-liver
${BB_PYTHON:-python3} 03_sc.py
