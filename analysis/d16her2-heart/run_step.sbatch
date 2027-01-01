#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_d16her2-heart_03 analysis/d16her2-heart/run_step.sbatch 03_shares.py 04_abundance.py
#   sbatch --wait --job-name=bb_d16her2-heart_fetch analysis/d16her2-heart/run_step.sbatch fetch_data.sh
# Memory and time can be raised per step with sbatch --mem/--time on the command line.
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, scipy and matplotlib.
#SBATCH --job-name=bb_d16her2-heart
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  case "$step" in
    *.sh) bash "analysis/d16her2-heart/${step}" ;;
    *)    ${BB_PYTHON:-python3} -u "analysis/d16her2-heart/${step}" ;;
  esac
done
