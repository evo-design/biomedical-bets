#!/bin/bash
# Runs one or more pipeline steps in order inside one SLURM job. Submit from the repository root, for example
#   sbatch --wait --job-name=bb_the1c-slc13a3_compute analysis/the1c-slc13a3/run_step.sbatch 01_fetch_junctions.py
# Set BB_PYTHON to an interpreter with pandas, numpy, scipy, pyfaidx and matplotlib (default python3).
#SBATCH --job-name=bb_the1c-slc13a3
# The partition name is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
if [ "$#" -eq 0 ]; then echo "usage: run_step.sbatch step.py [step.py ...]" >&2; exit 2; fi
for step in "$@"; do
  echo "== $step $(date +%H:%M:%S)"
  ${BB_PYTHON:-python3} -u "analysis/the1c-slc13a3/${step}"
done
