#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait analysis/vole-g6pc2-loss/run_step.sbatch 01_toga.py
# Set BB_PYTHON to an interpreter with pandas and pyarrow, and MINIPROT to a miniprot (0.18) binary.
#SBATCH --job-name=bb_vole-g6pc2-loss_compute
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export MINIPROT="${MINIPROT:-miniprot}"
for step in "$@"; do
  echo "== ${step} $(date +%T)"
  ${BB_PYTHON:-python3} -u "analysis/vole-g6pc2-loss/${step}"
done
echo "== done $(date +%T)"
