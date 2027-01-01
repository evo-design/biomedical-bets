#!/bin/bash
#SBATCH --job-name=bb_prc2-drift-postmitotic_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=3:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/prc2-drift-postmitotic"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
PY="${BB_PYTHON:-python3}"
$PY 01_prep.py
$PY 02_drift.py
$PY 03_phylo.py
