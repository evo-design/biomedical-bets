#!/bin/bash
#SBATCH --job-name=bb_pafah1b2-garp_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/pafah1b2-garp/01_compute.sbatch
# Runs step 01 (convert ORCS screens and the Billmann xlsx tables) and step 02 (all analyses) in one job.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
${BB_PYTHON:-python3} analysis/pafah1b2-garp/01_extract.py
if [ "${STEP01_ONLY:-0}" != "1" ]; then
  ${BB_PYTHON:-python3} analysis/pafah1b2-garp/02_analysis.py
fi
