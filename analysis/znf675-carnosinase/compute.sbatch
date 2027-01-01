#!/bin/bash
# Steps 1-2 of analysis/znf675-carnosinase: Open Targets 26.12 extraction and the KZFP ChIP-exo counts.
# Submitted from the repository root by run_all.sh (sbatch --wait). About 5 minutes, one core, under 16 GB.
#SBATCH --job-name=bb_znf675-carnosinase_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_znf675-carnosinase_compute_%j.log
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/znf675-carnosinase
$PY -I $A/01_ot_extract.py
$PY -I $A/02_kzfp_chipexo.py
