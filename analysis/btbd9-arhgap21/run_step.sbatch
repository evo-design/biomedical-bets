#!/bin/bash
#SBATCH --job-name=bb_btbd9-arhgap21_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/bb_btbd9-arhgap21_compute_%j.log
# Compute steps of analysis/btbd9-arhgap21, submitted from the repository root by run_all.sh
# (about 5 minutes: reading DepMap and RNAi, four panels, Reactome, single screens, and BioPlex).
# STEPS selects steps (default: all five).
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/btbd9-arhgap21
for s in ${STEPS:-01_prepare 02_partners 03_reactome 04_rnai 05_screens}; do
  echo "== $s $(date +%T)"
  $PY -I $A/$s.py
done
