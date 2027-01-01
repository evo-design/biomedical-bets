#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_replaceable-lineages_compute analysis/replaceable-lineages/run_step.sbatch 02_surface.py 03_tcga_extract.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, pyarrow, openpyxl, scipy and matplotlib.
#SBATCH --job-name=bb_replaceable-lineages
# The partition names are specific to our cluster; change them for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/replaceable-lineages"
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "${step}"
done
