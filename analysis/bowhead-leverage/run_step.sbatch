#!/bin/bash
# Steps 03-06 of the bowhead-leverage analysis in one job (submit from the repository root; run_all.sh does this):
#   sbatch --wait analysis/bowhead-leverage/run_step.sbatch
#SBATCH --job-name=bb_bowhead-leverage_steps
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
# relative BB_DATA and BB_PUBLIC are taken from the submission directory (the repository root)
case "${BB_DATA:-data}" in /*) export BB_DATA ;; *) export BB_DATA="$SLURM_SUBMIT_DIR/${BB_DATA:-data}" ;; esac
case "${BB_PUBLIC:-}" in ""|/*) ;; *) export BB_PUBLIC="$SLURM_SUBMIT_DIR/$BB_PUBLIC" ;; esac
cd "$SLURM_SUBMIT_DIR/analysis/bowhead-leverage"
PY="${BB_PYTHON:-python3}"
export PATH="$(dirname "$(command -v "$PY")"):$PATH"
$PY 03_runs_table.py
$PY 04_singletons.py 16
$PY 05_rawcheck.py 16
$PY 06_published.py 16
