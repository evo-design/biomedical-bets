#!/bin/bash
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Run one or more Python steps of the short-read-neojunctions analysis in order, in one SLURM job (the cluster caps
# running jobs per user, so steps are chained). From the repository root:
#   sbatch --wait -J bb_short-read-neojunctions_steps analysis/short-read-neojunctions/step.sbatch 06_kmer_scan.py ...
set -euo pipefail
export POLARS_MAX_THREADS=${SLURM_CPUS_PER_TASK:-4} OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
PY="${BB_PYTHON:-python3}"
cd analysis/short-read-neojunctions
for s in "$@"; do
  echo "== $s $(date)"
  "$PY" "$s"
done
echo "== done $(date)"
