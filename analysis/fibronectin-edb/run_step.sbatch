#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait --job-name=bb_fibronectin-edb_compute analysis/fibronectin-edb/run_step.sbatch 02_shares.py 03_arteries.py
# Memory and time can be raised per step with sbatch --mem/--time on the command line.
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, scipy and matplotlib.
#SBATCH --job-name=bb_fibronectin-edb
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  case "$step" in
    *.sh) bash "analysis/fibronectin-edb/${step}" ;;
    *)    ${BB_PYTHON:-python3} -u "analysis/fibronectin-edb/${step}" ;;
  esac
done
