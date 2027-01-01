#!/bin/bash
#SBATCH --job-name=bb_tead-score-stroma_extract
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/tead-score-stroma/01_extract.sbatch
# Runs 01_wu_extract.py (single-cell counts, about 2 minutes on a compute node).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=1
${BB_PYTHON:-python3} analysis/tead-score-stroma/01_wu_extract.py
