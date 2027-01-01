#!/bin/bash
#SBATCH --job-name=bb_itga3-tead-marker_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/itga3-tead-marker/01_compute.sbatch
# Optional: runs step 01 (parse inputs) and step 02 (all statistics) in one job; run_all.sh uses it when BB_SLURM=1.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
${BB_PYTHON:-python3} analysis/itga3-tead-marker/01_extract.py
${BB_PYTHON:-python3} analysis/itga3-tead-marker/02_analysis.py
