#!/bin/bash
#SBATCH --job-name=bb_erk2-mek-proxy_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/erk2-mek-proxy/01_compute.sbatch
# Runs step 01 (per-line table and CRISPR matrix) and step 02 (all regressions, predictions and the scan) in one job.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
${BB_PYTHON:-python3} analysis/erk2-mek-proxy/01_extract.py
${BB_PYTHON:-python3} analysis/erk2-mek-proxy/02_analysis.py
