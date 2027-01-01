#!/bin/bash
#SBATCH --job-name=bb_hsd1-mouse-potency_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=2:00:00
#SBATCH --output=data/logs/%x_%j.log
# Streams the 5.7 GB BindingDB table out of its zip, extracts potency tables from the ChEMBL 37 SQLite
# file, and runs the panel analysis (about 10 minutes). Submit from the repository root:
#   sbatch --wait analysis/hsd1-mouse-potency/01_extract.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd analysis/hsd1-mouse-potency
${BB_PYTHON:-python3} 01_extract.py
${BB_PYTHON:-python3} 02_analyze.py
