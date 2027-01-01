#!/bin/bash
# Runs one or more pipeline steps in order inside one SLURM job. Submit from the repository root, for example
#   sbatch --wait --job-name=bb_l1-met-placenta_compute analysis/l1-met-placenta/run_step.sbatch 01_metadata.py 02_label_runs.py
# Set BB_PYTHON to an interpreter with pandas, numpy, scipy, pyfaidx and matplotlib (default python3).
#SBATCH --job-name=bb_l1-met-placenta
# The partition name is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
if [ "$#" -eq 0 ]; then echo "usage: run_step.sbatch step.py [step.py ...]" >&2; exit 2; fi
for step in "$@"; do
  echo "== $step $(date +%H:%M:%S)"
  ${BB_PYTHON:-python3} -u "analysis/l1-met-placenta/${step}"
done
