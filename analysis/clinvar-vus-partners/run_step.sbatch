#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_clinvar-vus-partners_compute analysis/clinvar-vus-partners/run_step.sbatch \
#     "01_extract.py 2020-12" 02_trajectories.py
# Each argument is one step: a script name followed by its arguments. Set BB_PYTHON to the interpreter of an
# environment with numpy, pandas (with pyarrow) and polars.
#SBATCH --job-name=bb_clinvar-vus-partners
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export POLARS_MAX_THREADS="${SLURM_CPUS_PER_TASK:-4}"
for step in "$@"; do
  echo "== ${step}"
  set -- $step
  script="$1"; shift
  ${BB_PYTHON:-python3} -u "analysis/clinvar-vus-partners/${script}" "$@"
done
