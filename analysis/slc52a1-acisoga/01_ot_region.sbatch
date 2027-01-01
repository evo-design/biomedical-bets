#!/bin/bash
#SBATCH --job-name=bb_slc52a1-acisoga_ot
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_slc52a1-acisoga_ot_%j.log
# Step 1: Open Targets 26.12 extraction for the 17p13.2 acisoga locus (reads about 16 GB of parquet).
# Submit from the repository root: sbatch --wait analysis/slc52a1-acisoga/01_ot_region.sbatch
set -euo pipefail
PY="${BB_PYTHON:-python3}"
"$PY" analysis/slc52a1-acisoga/01_ot_region.py
