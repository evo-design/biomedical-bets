#!/bin/bash
#SBATCH --job-name=bb_oligo-aging-genes_stats
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/oligo-aging-genes/02_compute.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd analysis/oligo-aging-genes
${BB_PYTHON:-python3} 01_xim_pb.py
${BB_PYTHON:-python3} 02_stats.py
