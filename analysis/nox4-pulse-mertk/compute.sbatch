#!/bin/bash
#SBATCH --job-name=bb_nox4-pulse-mertk_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:30:00
#SBATCH --output=data/logs/%x_%j.log
# Step 1: Open Targets locus tables for the NOX4 region (reads filtered slices of the 26.12 parquet outputs).
# Step 2: LD between the two lead variants (cached Ensembl REST responses). Submit from the repository root:
#   sbatch --wait analysis/nox4-pulse-mertk/compute.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
PY=${BB_PYTHON:-python3}
A=analysis/nox4-pulse-mertk
$PY $A/01_ot_nox4.py
$PY $A/02_ld.py
