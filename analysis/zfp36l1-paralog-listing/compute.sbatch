#!/bin/bash
# Compute step of analysis/zfp36l1-paralog-listing: record trail, ClinVar, expression, and GenCC scan.
# Submitted by run_all.sh from the repository root (one core; requests 6 GB and uses about 1 GB; about 2 minutes once
# the inputs are downloaded).
#SBATCH --job-name=bb_zfp36l1-paralog-listing_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_zfp36l1-paralog-listing_compute_%j.log
set -euo pipefail
PY="${BB_PYTHON:-python3}"
cd analysis/zfp36l1-paralog-listing
$PY 01_records.py
$PY 02_clinvar.py
$PY 03_expression.py
$PY 04_scan.py
