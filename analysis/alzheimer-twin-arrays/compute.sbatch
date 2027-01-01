#!/bin/bash
#SBATCH --job-name=bb_alzheimer-twin-arrays_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_alzheimer-twin-arrays_compute_%j.log
# Steps 1 and 3 of analysis/alzheimer-twin-arrays (array overlap; refits and random-label test). Submitted from the
# repository root by run_all.sh. BB_PYTHON chooses the interpreter.
set -euo pipefail
A=analysis/alzheimer-twin-arrays
PY="${BB_PYTHON:-python3}"
# single-threaded BLAS keeps the linear fits bit-stable across nodes; random forests use the allocated cores
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$PY" $A/01_overlap.py
"$PY" $A/03_validation.py
