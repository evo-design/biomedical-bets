#!/bin/bash
#SBATCH --job-name=bb_isn_step
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Runs one pipeline step on SLURM. Submit from the repository root, for example:
#   sbatch --job-name=bb_isn_frames analysis/impossible-survival-numbers/step.sbatch 02_frames.py
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
cd analysis/impossible-survival-numbers
${BB_PYTHON:-python3} "$@"
