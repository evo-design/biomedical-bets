#!/bin/bash
#SBATCH --job-name=bb_cortex-aging-windows_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/%x_%j.log
# Steps 01 and 02 of analysis/cortex-aging-windows (about 15 minutes). Submit from the repository root.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
$PY analysis/cortex-aging-windows/01_compute.py
$PY analysis/cortex-aging-windows/02_bootstrap.py
