#!/bin/bash
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=data/logs/%x_%j.log
# Run one or more Python steps of the splice-junction-gates analysis in order, in one SLURM job (the cluster caps
# running jobs per user, so short steps are chained). From the repository root:
#   sbatch --wait -J bb_splice-junction-gates_steps analysis/splice-junction-gates/step.sbatch 01_fetch_snaptron.py 02_tables.py ...
# SpliceAI and Pangolin (05_score.py) run on CPU with the thread settings below.
set -euo pipefail
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} \
       TF_NUM_INTRAOP_THREADS=${SLURM_CPUS_PER_TASK:-8} TF_NUM_INTEROP_THREADS=2 CUDA_VISIBLE_DEVICES=""
PY="${BB_PYTHON:-python3}"
cd analysis/splice-junction-gates
for s in "$@"; do
  echo "== $s $(date)"
  "$PY" "$s"
done
echo "== done $(date)"
