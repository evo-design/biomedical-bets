#!/bin/bash
#SBATCH --job-name=bb_il18bp-attack-locus_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/bb_il18bp-attack-locus_compute_%j.log
# Compute steps 1-6 in one job (submit from the repository root:
#   sbatch --wait analysis/il18bp-attack-locus/compute.sbatch).
set -euo pipefail
A=analysis/il18bp-attack-locus
PY="${BB_PYTHON:-python3}"
for s in 01_grafts 02_adult_cytokines 03_single_stimuli 04_viral 05_bulk 06_adult_rest; do
  echo "== $s $(date +%T)"
  "$PY" -I "$A/$s.py"
done
echo "== compute done $(date +%T)"
