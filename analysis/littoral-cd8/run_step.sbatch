#!/bin/bash
#SBATCH --job-name=bb_littoral-cd8_step
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Run one python step of analysis/littoral-cd8 on a compute node. Submit from the repository root:
#   sbatch --wait --job-name=bb_littoral-cd8_01 analysis/littoral-cd8/run_step.sbatch 01_hpa.py
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
${BB_PYTHON:-python3} analysis/littoral-cd8/"$1"
