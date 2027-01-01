#!/bin/bash
# Step 1 of analysis/ctsh-coronary-locus: Open Targets 26.12 extraction.
# Submitted from the repository root by run_all.sh (sbatch --wait). About 10 minutes, one core, under 16 GB.
#SBATCH --job-name=bb_ctsh-coronary-locus_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_ctsh-coronary-locus_compute_%j.log
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/ctsh-coronary-locus
$PY -I $A/01_ot_extract.py
