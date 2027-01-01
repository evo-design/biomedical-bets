#!/bin/bash
#SBATCH --job-name=bb_tpk1-pyruvate_ot
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_tpk1-pyruvate_ot_%j.log
# Optional SLURM wrapper for step 01 (run_all.sh runs it directly; it reads the Open Targets files one at a time).
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
cd analysis/tpk1-pyruvate
"${BB_PYTHON:-python3}" 01_ot.py
