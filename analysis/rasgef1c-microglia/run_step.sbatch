#!/bin/bash
# Run one or more python steps of analysis/rasgef1c-microglia on a compute node, in order. Submit from the repository
# root, for example:
#   sbatch --wait --job-name=bb_rasgef1c-microglia_census analysis/rasgef1c-microglia/run_step.sbatch 00_census_pull.py
# The interpreter is $STEP_PY if set, else $BB_PYTHON, else python3. Arguments after "--" go to every step.
# The partition names are specific to our cluster; change or drop them elsewhere.
#SBATCH --job-name=bb_rasgef1c-microglia
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/rasgef1c-microglia"
steps=(); args=()
while [[ $# -gt 0 ]]; do
    if [[ "$1" == "--" ]]; then shift; args=("$@"); break; fi
    steps+=("$1"); shift
done
for s in "${steps[@]}"; do
    echo "== $s $(date)"
    ${STEP_PY:-${BB_PYTHON:-python3}} -u "$s" "${args[@]}"
done
