#!/bin/bash
# Generic wrapper for one pipeline step. Submit from the repository root, for example:
#   sbatch --job-name=bb_polya-brakes_04 analysis/polya-brakes/run_step.sbatch 04_junction_census.py
#   sbatch --job-name=bb_polya-brakes_07f1 analysis/polya-brakes/run_step.sbatch 07_living_tissue.py fetch 1 3
# Set BB_PYTHON to the interpreter of an environment with the packages listed in README.md.
#SBATCH --job-name=bb_polya-brakes
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
step="$1"; shift
${BB_PYTHON:-python3} -u "analysis/polya-brakes/${step}" "$@"
