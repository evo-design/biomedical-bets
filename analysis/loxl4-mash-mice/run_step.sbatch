#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_loxl4-mash-mice_compute analysis/loxl4-mash-mice/run_step.sbatch 01_bulk_human.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, scipy and matplotlib.
#SBATCH --job-name=bb_loxl4-mash-mice
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  (cd analysis/loxl4-mash-mice && ${BB_PYTHON:-python3} -u "${step}")
done
