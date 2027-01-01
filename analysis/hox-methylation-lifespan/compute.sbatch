#!/bin/bash
#SBATCH --job-name=bb_hox-methylation-lifespan_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_hox-methylation-lifespan_compute_%j.out
# Convert the beta matrix to parquet (cached) and fit the models. Run from the repository root.
set -euo pipefail
A=analysis/hox-methylation-lifespan
PY="${BB_PYTHON:-python3}"
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
$PY -I $A/01_prep.py
$PY -I $A/02_models.py
