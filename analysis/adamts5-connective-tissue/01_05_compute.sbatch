#!/bin/bash
#SBATCH --job-name=bb_adamts5-connective-tissue_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/adamts5-connective-tissue/01_05_compute.sbatch
# Runs the five analysis steps in order (about a minute in total).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
PY="${BB_PYTHON:-python3}"
A=analysis/adamts5-connective-tissue
for s in 01_gwas_catalog 02_gtex 03_finngen 04_panukb 05_ctgov; do
  echo "== $s"
  $PY -I $A/$s.py
done
