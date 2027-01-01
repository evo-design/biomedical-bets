#!/bin/bash
# Compute steps 01 to 05 of analysis/arhgap36-fetal-muscle in one SLURM job (about 5 minutes, 1 core, under 8 GB).
# Submit from the repository root:
#   sbatch --wait analysis/arhgap36-fetal-muscle/run_compute.sbatch
#SBATCH --job-name=bb_arhgap36-fetal-muscle_compute
# The partition names are specific to our cluster; change them for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/arhgap36-fetal-muscle"
PY="${BB_PYTHON:-python3}"
$PY 01_gtex_extract.py
$PY 02_gtex_models.py
$PY 03_cohorts.py
$PY 04_mouse.py
$PY 05_fetal.py
