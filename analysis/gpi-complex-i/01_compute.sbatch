#!/bin/bash
#SBATCH --job-name=bb_gpi-complex-i_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/gpi-complex-i/01_compute.sbatch
# Runs step 01 (extract calls and matrices) and step 02 (all regressions) in one job.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
${BB_PYTHON:-python3} analysis/gpi-complex-i/01_extract.py
${BB_PYTHON:-python3} analysis/gpi-complex-i/02_analysis.py
