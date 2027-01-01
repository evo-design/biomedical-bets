#!/bin/bash
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Run one or more Python steps of the sema6a-neo-exon analysis in order, in one SLURM job (the cluster caps running
# jobs per user, so steps are chained). Submit from the repository root, for example:
#   sbatch --wait -J bb_sema6a-neo-exon_sra analysis/sema6a-neo-exon/step.sbatch 04_sra.py
# The partition names are specific to our cluster; change them for yours. Set BB_PYTHON to choose the interpreter.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
cd analysis/sema6a-neo-exon
for s in "$@"; do
  echo "== $s $(date)"
  "$PY" -u "$s"
done
echo "== done $(date)"
