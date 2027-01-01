#!/bin/bash
#SBATCH --job-name=bb_parathyroid-1p32_scan
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_parathyroid-1p32_scan_%j.log
# Genome-wide calcium-lead scan of Pan-UKBB and lookups in the full UK Biobank PTH and BioVU files.
# Submitted from the repository root by run_all.sh (sbatch --wait).
set -euo pipefail
"${BB_PYTHON:-python3}" analysis/parathyroid-1p32/01_scan.py
