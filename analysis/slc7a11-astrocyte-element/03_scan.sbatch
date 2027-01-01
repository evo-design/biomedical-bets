#!/bin/bash
# Genome-wide window scan for analysis/slc7a11-astrocyte-element (reads the whole atlas count matrix once).
# Submit from the repository root: sbatch --wait analysis/slc7a11-astrocyte-element/03_scan.sbatch
# The partition line is specific to our cluster.
#SBATCH --job-name=bb_slc7a11-astrocyte-element_scan
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/bb_slc7a11-astrocyte-element_scan_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}/analysis/slc7a11-astrocyte-element"
"${BB_PYTHON:-python3}" 03_scan.py --workers 4
