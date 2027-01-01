#!/bin/bash
#SBATCH --job-name=bb_tumoursphere-screens_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/tumoursphere-screens/01_compute.sbatch (or BB_SLURM=1 run_all.sh)
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
${BB_PYTHON:-python3} analysis/tumoursphere-screens/01_compute.py
