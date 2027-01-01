#!/bin/bash
#SBATCH --job-name=bb_bromotryptophan-txndc16_all
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/bromotryptophan-txndc16/compute.sbatch
# Runs fetch_data.sh (first download about 20-30 minutes, network-bound; cached files are kept) and steps 01 to 04
# (about 2 minutes).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/bromotryptophan-txndc16
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
bash $A/fetch_data.sh
$PY $A/01_lookup.py
$PY $A/02_coloc.py
$PY $A/03_mr.py
$PY $A/04_gtex.py
