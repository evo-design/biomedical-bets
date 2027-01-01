#!/bin/bash
#SBATCH --job-name=bb_aav-trial-terminations_step
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=data/logs/bb_aav-trial-terminations_%j.log
# Run one step of the analysis on SLURM from the repository root, e.g.
#   sbatch --wait analysis/aav-trial-terminations/run_step.sbatch 03_analysis.py
set -euo pipefail
"${BB_PYTHON:-python3}" -I analysis/aav-trial-terminations/"$1"
