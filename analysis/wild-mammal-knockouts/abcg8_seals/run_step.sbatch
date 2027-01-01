#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_wmk_abcg8_seals_compute analysis/wild-mammal-knockouts/abcg8_seals/run_step.sbatch 01_windows.py
# Set BB_PYTHON to an interpreter with pandas and biopython, and MINIMAP2 to a minimap2 (2.2x) binary.
#SBATCH --job-name=bb_wmk_abcg8_seals
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
export MINIMAP2="${MINIMAP2:-minimap2}"
for step in "$@"; do
  echo "== ${step} $(date +%T)"
  ${BB_PYTHON:-python3} -u "analysis/wild-mammal-knockouts/abcg8_seals/${step}"
done
