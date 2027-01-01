#!/bin/bash
#SBATCH --job-name=bb_islet-cytokine-sstr2_compute
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/islet-cytokine-sstr2/compute.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/islet-cytokine-sstr2
PY="${BB_PYTHON:-python3}"
for s in 01_bulk.py 02_singlecell.py 03_hpap.py 04_npod.py; do
  echo "== $s $(date)"
  $PY -u $A/$s
done
echo "compute done"
