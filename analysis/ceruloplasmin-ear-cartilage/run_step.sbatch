#!/bin/bash
# Run one or more pipeline steps, in order, in one SLURM job. Submit from the repository root, for example:
#   sbatch --wait analysis/ceruloplasmin-ear-cartilage/run_step.sbatch 01_rabbit_mouse_ear.py 02_spiny_mouse_ear_cells.py
# Set BB_PYTHON to the interpreter of an environment with numpy, pandas, scipy, openpyxl, and matplotlib.
#SBATCH --job-name=bb_ceruloplasmin-ear-cartilage_compute
# The partition names are specific to our cluster; change them for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
for step in "$@"; do
  echo "== ${step}"
  (cd analysis/ceruloplasmin-ear-cartilage && ${BB_PYTHON:-python3} -u "${step}")
done
