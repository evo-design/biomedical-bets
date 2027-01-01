#!/bin/bash
#SBATCH --job-name=bb_pouch-ileum-copy_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/pouch-ileum-copy/01_compute.sbatch
# Runs 00_inputs.py (digests of the GEO files), 01_merged.py (merged release: block identity, content hashes, sparse
# integer matrix; about 30 min) and 02_deposits.py (merged blocks against the 103 per-sample files; about 15 min).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
PY="${BB_PYTHON:-python3}"
cd analysis/pouch-ileum-copy
date
$PY 00_inputs.py
$PY 01_merged.py
date
$PY 02_deposits.py
date
