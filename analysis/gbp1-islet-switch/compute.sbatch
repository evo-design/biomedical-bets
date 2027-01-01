#!/bin/bash
#SBATCH --job-name=bb_gbp1-islet-switch_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/bb_gbp1-islet-switch_compute_%j.log
# Compute steps 1-6 in one job (submit from the repository root: sbatch --wait analysis/gbp1-islet-switch/compute.sbatch).
set -euo pipefail
A=analysis/gbp1-islet-switch
PY="${BB_PYTHON:-python3}"
for s in 01_scislet 02_adult_beta 03_maestas 04_bulk_islets 05_viral 06_select; do
  echo "== $s $(date +%T)"
  "$PY" -I "$A/$s.py"
done
echo "== compute done $(date +%T)"
