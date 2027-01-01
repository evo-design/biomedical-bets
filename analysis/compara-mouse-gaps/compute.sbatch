#!/bin/bash
#SBATCH --job-name=bb_compara-mouse-gaps_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=data/logs/bb_compara-mouse-gaps_compute_%j.log
#SBATCH --requeue
# Strict set, identity test, reciprocal best hits, local Compara checks, mechanism sample, and reach (01-06).
# Run from the repository root (run_all.sh submits it).
set -euo pipefail
A=analysis/compara-mouse-gaps
PY="${BB_PYTHON:-python3}"
export THREADS=16
cd $A
for s in 01_strict_set.py 02_identity.py 03_rbh.py 04_compara_local.py 05_mechanism.py 06_reach.py; do
  echo "== $s $(date)"
  $PY $s
done
echo "== done $(date)"
