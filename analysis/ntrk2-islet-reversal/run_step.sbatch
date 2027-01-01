#!/bin/bash
# Run one or more python steps of analysis/ntrk2-islet-reversal on a compute node, in order. Submit from the repository
# root, for example:
#   sbatch --wait --job-name=bb_ntrk2-islet-reversal_census analysis/ntrk2-islet-reversal/run_step.sbatch 00_census_pull.py
# The interpreter is $STEP_PY if set, else $BB_PYTHON, else python3.
# The partition names are specific to our cluster; change or drop them elsewhere.
#SBATCH --job-name=bb_ntrk2-islet-reversal
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/ntrk2-islet-reversal"
for s in "$@"; do
    echo "== $s $(date)"
    ${STEP_PY:-${BB_PYTHON:-python3}} -u "$s"
done
