#!/bin/bash
#SBATCH --job-name=bb_organ-clock-coupling_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=3:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/organ-clock-coupling"
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
"${BB_PYTHON:-python3}" 01_extract.py
"${BB_PYTHON:-python3}" 02_coupling.py
