#!/bin/bash
#SBATCH --job-name=bb_fly-mouse-aging-agreement_stats
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/fly-mouse-aging-agreement/02_compute.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
cd analysis/fly-mouse-aging-agreement
${BB_PYTHON:-python3} 01_xim_pb.py
${BB_PYTHON:-python3} 01_fly_pb.py
${BB_PYTHON:-python3} 01_orthologs.py
${BB_PYTHON:-python3} 02_stats.py
