#!/bin/bash
#SBATCH --job-name=bb_ascl1-aging-cortex_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/ascl1-aging-cortex/02_compute.sbatch [extract steps]
# Without arguments it runs every extraction step, then the statistics (a few minutes in total).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd analysis/ascl1-aging-cortex
${BB_PYTHON:-python3} 01_extract.py "$@"
${BB_PYTHON:-python3} 02_stats.py
