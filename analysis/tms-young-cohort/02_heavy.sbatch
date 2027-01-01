#!/bin/bash
#SBATCH --job-name=bb_tms-young-cohort_heavy
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=72G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/tms-young-cohort/02_heavy.sbatch
# Runs the steps that read the large inputs: both Tabula Muris Senis single-cell files, the bulk series, and GTEx.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/tms-young-cohort"
PY=${BB_PYTHON:-python3}
$PY 02_tms.py ss2
$PY 02_tms.py 10x
$PY 03_bulk.py
$PY 04_gtex.py
