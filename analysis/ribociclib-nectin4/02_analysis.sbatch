#!/bin/bash
#SBATCH --job-name=bb_ribociclib-nectin4_analysis
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/ribociclib-nectin4/02_analysis.sbatch
# Runs the FELINE analysis (02) and the bulk cohorts (03); each takes under a minute.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=1
${BB_PYTHON:-python3} analysis/ribociclib-nectin4/02_feline.py
${BB_PYTHON:-python3} analysis/ribociclib-nectin4/03_bulk_cohorts.py
