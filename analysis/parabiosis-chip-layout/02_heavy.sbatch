#!/bin/bash
#SBATCH --job-name=bb_parabiosis-chip-layout_heavy
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/parabiosis-chip-layout/02_heavy.sbatch
# Runs the chip layout, the array clocks (GSE223748 betas, 4.5 GB), the RRBS measures (46 coverage files), and the
# array-RRBS comparison (bootstrap).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/parabiosis-chip-layout"
PY=${BB_PYTHON:-python3}
$PY 01_layout.py
$PY 02_array_clock.py
$PY 03_rrbs.py
$PY 04_compare.py
