#!/bin/bash
# Step 2 of analysis/adh1a-gluconate: Open Targets 26.12 extraction (02_ot_extract.py).
# Submitted from the repository root by run_all.sh (sbatch --wait). A few minutes, under 16 GB.
#SBATCH --job-name=bb_adh1a-gluconate_ot
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_adh1a-gluconate_ot_%j.log
set -euo pipefail
PY="${BB_PYTHON:-python3}"
$PY -I analysis/adh1a-gluconate/02_ot_extract.py
