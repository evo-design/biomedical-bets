#!/bin/bash
#SBATCH --job-name=bb_isn_download
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/impossible-survival-numbers/01_download.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
cd analysis/impossible-survival-numbers
${BB_PYTHON:-python3} 01_download.py
