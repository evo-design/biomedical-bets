#!/bin/bash
#SBATCH --job-name=bb_lost-genes-lifespan_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/lost-genes-lifespan/01_compute.sbatch
# Steps 01 (parse TOGA), 02 (species table) and 03 (scans with 1,000 simulated traits, 16 worker processes).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
A=analysis/lost-genes-lifespan
PY="${BB_PYTHON:-python3}"
cd $A
$PY 01_parse_toga.py
$PY 02_species.py
$PY 03_scan.py "${NSIM:-1000}" 16
