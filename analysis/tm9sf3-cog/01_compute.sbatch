#!/bin/bash
#SBATCH --job-name=bb_tm9sf3-cog_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/tm9sf3-cog/01_compute.sbatch
# Runs step 01 (DepMap decorrelation and similarities, HAP1 qGI similarities, Project Score, K562 lookup; about 5 minutes,
# under 3 GB).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
cd analysis/tm9sf3-cog
${BB_PYTHON:-python3} 01_compute.py
