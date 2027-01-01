#!/bin/bash
#SBATCH --job-name=bb_tead-score-stroma_analysis
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/tead-score-stroma/02_analysis.sbatch
# Runs 02_wu_analysis.py (matched comparison, bootstrap and split halves), 03_tcga.py (TCGA tables) and
# 04_feline.py (FELINE baseline biopsies).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=1
${BB_PYTHON:-python3} analysis/tead-score-stroma/02_wu_analysis.py
${BB_PYTHON:-python3} analysis/tead-score-stroma/03_tcga.py
${BB_PYTHON:-python3} analysis/tead-score-stroma/04_feline.py
