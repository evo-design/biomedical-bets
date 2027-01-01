#!/bin/bash
#SBATCH --job-name=bb_rodent-lifespan-genes_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_rodent-lifespan-genes_compute_%j.out
# Extract the Salmon tables (cached), compute counts, nulls, and phylogenetic regressions, and read Table S2 of Lu et al. 2022. Run from the repository root.
set -euo pipefail
A=analysis/rodent-lifespan-genes
PY="${BB_PYTHON:-python3}"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
$PY -I $A/01_extract.py
$PY -I $A/02_counts.py
$PY -I $A/03_lu_table.py
