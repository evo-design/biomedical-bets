#!/bin/bash
# Steps 1-2 of analysis/apoh-missense-lifespan: Open Targets 26.12 extraction and the longevity-GWAS windows.
# Submitted from the repository root by run_all.sh (sbatch --wait). About 10 minutes, one core, under 16 GB.
#SBATCH --job-name=bb_apoh-missense-lifespan_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_apoh-missense-lifespan_compute_%j.log
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/apoh-missense-lifespan
$PY -I $A/01_ot_extract.py
$PY -I $A/02_outcome_windows.py
