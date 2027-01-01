#!/bin/bash
#SBATCH --job-name=bb_zoo-necropsy-names_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/bb_zoo-necropsy-names_compute_%j.log
# Phylogenetic refits of analysis/zoo-necropsy-names (03_pgls.py: drop sets and a 300-draw random-drop null, spread
# over the job's CPUs; about 10 minutes). Submitted from the repository root by run_all.sh.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BB_NPROC="${SLURM_CPUS_PER_TASK:-4}"
(cd analysis/zoo-necropsy-names && $PY 03_pgls.py)
