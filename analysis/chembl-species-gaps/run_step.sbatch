#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_chembl-species-gaps_compute analysis/chembl-species-gaps/run_step.sbatch 01_extract.py
# Set BB_PYTHON to the interpreter of an environment with pandas, pyarrow, scipy, statsmodels, biopython, and matplotlib.
#SBATCH --job-name=bb_chembl-species-gaps
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "analysis/chembl-species-gaps/${step}"
done
