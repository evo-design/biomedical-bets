#!/bin/bash
# Compute step of analysis/il1a-rodent-liver: input checksums, bulk tables, and single-cell tables.
# Submitted by run_all.sh from the repository root (one core, under 2 GB, about 1 minute).
#SBATCH --job-name=bb_il1a-rodent-liver_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_il1a-rodent-liver_compute_%j.log
set -euo pipefail
PY="${BB_PYTHON:-python3}"
cd analysis/il1a-rodent-liver
$PY 01_bulk.py
$PY 02_singlecell.py
