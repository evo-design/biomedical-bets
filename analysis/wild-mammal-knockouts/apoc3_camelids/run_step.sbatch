#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_wmk_apoc3_camelids_compute analysis/wild-mammal-knockouts/apoc3_camelids/run_step.sbatch 01_toga.py
# Set BB_PYTHON to an interpreter with pandas, biopython, and matplotlib, and MINIPROT to a miniprot (0.18) binary.
#SBATCH --job-name=bb_wmk_apoc3_camelids
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:30:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
export MINIPROT="${MINIPROT:-miniprot}"
for step in "$@"; do
  echo "== ${step} $(date +%T)"
  ${BB_PYTHON:-python3} -u "analysis/wild-mammal-knockouts/apoc3_camelids/${step}"
done
