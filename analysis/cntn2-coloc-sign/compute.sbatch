#!/bin/bash
# Step 1 of analysis/cntn2-coloc-sign: Open Targets 26.12 extraction and colocalization-sign recomputation.
# Submitted from the repository root by run_all.sh (sbatch --wait). About 15 minutes, under 64 GB.
#SBATCH --job-name=bb_cntn2-coloc-sign_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_cntn2-coloc-sign_compute_%j.log
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/cntn2-coloc-sign
$PY -I $A/01_ot_extract.py
