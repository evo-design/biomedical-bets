#!/bin/bash
#SBATCH --job-name=bb_cd28-mouse-nk_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=0:30:00
#SBATCH --output=data/logs/bb_cd28-mouse-nk_compute_%j.log
#SBATCH --requeue
# Run 01_analyze.py for cd28-mouse-nk (streams AIDA & OneK1K raw .h5ad counts, ~5 min).
set -euo pipefail
A=analysis/cd28-mouse-nk
PY="${BB_PYTHON:-python3}"
(cd "$A" && "$PY" 01_analyze.py)
