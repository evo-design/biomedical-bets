#!/bin/bash
#SBATCH --job-name=bb_triploid-embryo-alu_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/triploid-embryo-alu/01_compute.sbatch
# Runs the three compute steps in order (peak-set contrasts, signal-level test, motif and depth checks).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/triploid-embryo-alu"
PY="${BB_PYTHON:-python3}"
$PY 01_peaks.py
$PY 02_signal.py
$PY 03_motif_depth.py
