#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_ipf-nk-capillary_compute analysis/ipf-nk-capillary/run_step.sbatch 01_score.py 02_tests.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, scipy, statsmodels and matplotlib.
#SBATCH --job-name=bb_ipf-nk-capillary
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "analysis/ipf-nk-capillary/${step}"
done
