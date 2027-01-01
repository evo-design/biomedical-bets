#!/bin/bash
#SBATCH --job-name=bb_ddx24-6q-dosage_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/bb_ddx24-6q-dosage_compute_%j.log
# Compute steps of analysis/ddx24-6q-dosage, submitted from the repository root by run_all.sh (about 25 minutes).
# STEPS (environment) lists the step scripts to run; the default is every compute step.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
A=analysis/ddx24-6q-dosage
for s in ${STEPS:-01_prep 02_tumors 03_lines}; do
  echo "== $s $(date +%T)"
  $PY -I $A/$s.py
done
