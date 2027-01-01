#!/bin/bash
# Step 1 of analysis/slc6a13-poison-exon: Open Targets 26.12 extraction at the SLC6A13 locus (reads 12 GB of parquet).
# Submitted from the repository root by run_all.sh. About 10 minutes, under 32 GB.
#SBATCH --job-name=bb_slc6a13-poison-exon_ot
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_slc6a13-poison-exon_ot_%j.log
set -euo pipefail
PY="${BB_PYTHON:-python3}"
$PY analysis/slc6a13-poison-exon/01_ot_extract.py
