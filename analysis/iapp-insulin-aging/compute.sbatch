#!/bin/bash
# Pseudobulk of the 48-donor single-cell islet atlas (reads about 10 GB of raw counts). Submitted by run_all.sh with
# sbatch --wait from the repository root.
#SBATCH --job-name=bb_iapp-insulin-aging_atlas
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
${BB_PYTHON:-python3} analysis/iapp-insulin-aging/03_atlas_pseudobulk.py
echo "atlas pseudobulk done"
