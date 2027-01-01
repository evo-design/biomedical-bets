#!/bin/bash
#SBATCH --job-name=bb_ileum-colon-swaps_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/ileum-colon-swaps/01_compute.sbatch
# Runs 00_inputs.py (digests and GEO record dates), 01_extract.py (parses the GSE193677 raw and adjusted matrices and
# the GSE109142 per-sample files into compact intermediates), 02_identity.py (identity rules, gene programs, sex check)
# and 03_metaplasia.py (metaplasia score analyses). About 5-10 min, under 8 GB.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
PY="${BB_PYTHON:-python3}"
cd analysis/ileum-colon-swaps
date
$PY 00_inputs.py > /dev/null
$PY 01_extract.py
$PY 02_identity.py > /dev/null
$PY 03_metaplasia.py > /dev/null
date
