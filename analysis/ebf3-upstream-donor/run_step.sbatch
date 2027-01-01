#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_ebf3-upstream-donor_compute analysis/ebf3-upstream-donor/run_step.sbatch 03_usage.py 06_splice_models.sh
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, scipy, and matplotlib.
#SBATCH --job-name=bb_ebf3-upstream-donor
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:30:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  case "$step" in
    *.sh) bash "analysis/ebf3-upstream-donor/${step}" ;;
    *)    ${BB_PYTHON:-python3} -u "analysis/ebf3-upstream-donor/${step}" ;;
  esac
done
