#!/bin/bash
# Run one or more python steps of analysis/choroid-ca4 on a compute node, in order. Submit from the repository root:
#   sbatch --wait --job-name=bb_choroid-ca4_02 analysis/choroid-ca4/run_step.sbatch 02_voigt_walchli.py
# The interpreter is $STEP_PY if set, else $BB_PYTHON, else python3. Arguments after "--" go to every step.
# The partition names are specific to our cluster; change or drop them elsewhere.
#SBATCH --job-name=bb_choroid-ca4
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/choroid-ca4"
steps=(); args=()
while [[ $# -gt 0 ]]; do
    if [[ "$1" == "--" ]]; then shift; args=("$@"); break; fi
    steps+=("$1"); shift
done
for s in "${steps[@]}"; do
    echo "== $s $(date)"
    ${STEP_PY:-${BB_PYTHON:-python3}} -u "$s" "${args[@]}"
done
