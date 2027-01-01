#!/bin/bash
#SBATCH --job-name=bb_cb1-fat-pericytes_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# All compute steps of analysis/cb1-fat-pericytes in one job (about 10 minutes). Submit from the repository root:
#   sbatch --wait analysis/cb1-fat-pericytes/compute.sbatch            # every step
#   sbatch --wait analysis/cb1-fat-pericytes/compute.sbatch 02 03      # only the named steps
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="${BB_PYTHON:-python3}"
A=analysis/cb1-fat-pericytes
steps="${*:-01 02 03 04}"
for s in $steps; do
  case "$s" in
    01) $PY $A/01_emont.py Hs; $PY $A/01_emont.py Mm ;;
    02) $PY $A/02_miranda.py ;;
    03) $PY $A/03_sarvari.py ;;
    04) $PY $A/04_emont_stats.py ;;
    *) echo "unknown step $s" >&2; exit 2 ;;
  esac
done
