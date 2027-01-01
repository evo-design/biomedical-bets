#!/bin/bash
#SBATCH --job-name=bb_ltr10f-colonocytes_step
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Generic wrapper: sbatch [--job-name ... --cpus-per-task ... --mem ...] analysis/ltr10f-colonocytes/run_step.sbatch SCRIPT [ARGS]
# Submit from the repository root. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
${BB_PYTHON:-python3} "$@"
