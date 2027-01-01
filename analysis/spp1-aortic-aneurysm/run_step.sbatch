#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_spp1-aortic-aneurysm_compute analysis/spp1-aortic-aneurysm/run_step.sbatch 01_ot_extract.py 02_coloc.py 03_cohorts.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, and pyarrow.
#SBATCH --job-name=bb_spp1-aortic-aneurysm
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  ${BB_PYTHON:-python3} -u "analysis/spp1-aortic-aneurysm/${step}"
done
