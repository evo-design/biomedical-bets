#!/bin/bash
# Run one or more python steps of analysis/ror1-alveolar-reversal on a compute node, in order. Submit from the repository
# root, for example:
#   sbatch --wait --job-name=bb_ror1-alveolar-reversal_compute analysis/ror1-alveolar-reversal/run_step.sbatch 01_gse136831.py
# Steps run with $BB_PYTHON (default python3), except the Census pull, which runs with $CENSUS_PY (cellxgene_census).
# The partition names are specific to our cluster; change or drop them elsewhere.
#SBATCH --job-name=bb_ror1-alveolar-reversal
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=05:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/ror1-alveolar-reversal"
for s in "$@"; do
    echo "== $s $(date)"
    case "$s" in
        *census_pull*) ${CENSUS_PY:-${BB_PYTHON:-python3}} -u "$s" ;;
        *) ${BB_PYTHON:-python3} -u "$s" ;;
    esac
done
echo "== finished $(date)"
