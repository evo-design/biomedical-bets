#!/bin/bash
#SBATCH --job-name=bb_counts-as-percentages_scan
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/counts-as-percentages/03_scan.sbatch
# Verifies the cached registry pages against their manifests, runs the full-registry scan and writes the text dumps
# of the sampled measures for reading (classified by a large language model, Claude Opus 5.5).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
cd analysis/counts-as-percentages
PY="${BB_PYTHON:-python3}"
$PY 01_download_registry.py main --verify
$PY 01_download_registry.py conditions --verify
$PY 03_scan.py
$PY 04_review_dump.py
