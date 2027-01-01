#!/bin/bash
#SBATCH --job-name=bb_plekhh3-pten_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/plekhh3-pten/01_compute.sbatch
# Runs step 01 (co-essentiality and robustness; about ten minutes) and step 01b (lineage-adjusted PTEN-context
# test; about four minutes, under 2 GB).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
cd analysis/plekhh3-pten
${BB_PYTHON:-python3} 01_compute.py
${BB_PYTHON:-python3} 01b_pten_context.py
