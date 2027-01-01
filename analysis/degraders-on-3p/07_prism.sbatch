#!/bin/bash
#SBATCH --job-name=bb_degraders-on-3p_prism
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/degraders-on-3p/07_prism.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
${BB_PYTHON:-python3} analysis/degraders-on-3p/07_prism.py
