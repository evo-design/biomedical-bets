#!/bin/bash
#SBATCH --job-name=bb_loh-allele-sensor_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/bb_loh-allele-sensor_compute_%j.out
# Submitted from the repository root by run_all.sh: gene table, per-gene fits of the four datasets, then the
# decision step (integration, counts, sensitivities, replication, controls, model-free check).
set -euo pipefail
# one BLAS/OpenMP thread per worker process (the fits run in a process pool)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="${BB_PYTHON:-python3}"
cd analysis/loh-allele-sensor
STEPS="${COMPUTE_STEPS:-01 02 03}"
for s in $STEPS; do
  case $s in
    01) $PY 01_gene_table.py ;;
    02) $PY 02_fit.py "${SLURM_CPUS_PER_TASK:-1}" ;;
    03) $PY 03_decide.py ;;
  esac
done
