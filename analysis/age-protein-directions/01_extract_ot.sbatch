#!/bin/bash
#SBATCH --job-name=bb_age-protein-directions_extract
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_age-protein-directions_extract_%j.out
# Step 1 of analysis/age-protein-directions: scan the Open Targets 26.12 colocalisation table (about 12 GB) for
# plasma-protein cis credible sets. Submit from the repository root: sbatch --wait analysis/age-protein-directions/01_extract_ot.sbatch
set -euo pipefail
"${BB_PYTHON:-python3}" analysis/age-protein-directions/01_extract_ot.py
