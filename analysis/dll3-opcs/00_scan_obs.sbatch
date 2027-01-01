#!/bin/bash
#SBATCH --job-name=bb_dll3-opcs_scan
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Provenance step, run once from the repository root (not part of run_all.sh):
#   CXG_SNAPSHOT=/path/to/census-2023-12-15-h5ads sbatch analysis/dll3-opcs/00_scan_obs.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
${BB_PYTHON:-python3} analysis/dll3-opcs/00_scan_obs.py "${CXG_SNAPSHOT:?set CXG_SNAPSHOT}" "${BB_DATA:-data}/dll3-opcs/obs_scan" 16
