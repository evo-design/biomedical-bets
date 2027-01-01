#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_jnk3-ipf-fibroblasts_compute analysis/jnk3-ipf-fibroblasts/run_step.sbatch 01_hlca_extract.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, scipy and matplotlib.
#SBATCH --job-name=bb_jnk3-ipf-fibroblasts
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  (cd analysis/jnk3-ipf-fibroblasts && ${BB_PYTHON:-python3} -u "${step}")
done
