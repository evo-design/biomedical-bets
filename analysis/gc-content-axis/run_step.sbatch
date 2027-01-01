#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_gc-content-axis_compute analysis/gc-content-axis/run_step.sbatch 01_gene_gc.py 02_series.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, scipy, statsmodels, pyfaidx and matplotlib.
#SBATCH --job-name=bb_gc-content-axis
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/gc-content-axis"
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "${step}"
done
