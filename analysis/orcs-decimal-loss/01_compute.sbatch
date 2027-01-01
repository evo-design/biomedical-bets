#!/bin/bash
#SBATCH --job-name=bb_orcs-decimal-loss_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/orcs-decimal-loss/01_compute.sbatch
# Runs steps 01 (scan of all 2,325 human ORCS screens, I/O bound, 2 to 15 minutes), 02 (the three records),
# 03 (the authors' files), 04 (AssayBench), and 04b (release and correction check, from saved pages) in one job.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
PY="${BB_PYTHON:-python3}"
A=analysis/orcs-decimal-loss
$PY -I $A/01_scan_orcs.py
$PY -I $A/02_orcs_three.py
$PY -I $A/03_sources.py
$PY -I $A/04_assaybench.py
$PY -I $A/04b_release_check.py
