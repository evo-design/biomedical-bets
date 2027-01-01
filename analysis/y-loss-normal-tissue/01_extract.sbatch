#!/bin/bash
#SBATCH --job-name=bb_y-loss-normal-tissue_extract
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/y-loss-normal-tissue/01_extract.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
${BB_PYTHON:-python3} analysis/y-loss-normal-tissue/01_extract.py
