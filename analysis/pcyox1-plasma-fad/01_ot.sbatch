#!/bin/bash
#SBATCH --job-name=bb_pcyox1-plasma-fad_ot
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_pcyox1-plasma-fad_ot_%j.log
# Step 1: Open Targets 26.12 credible sets and colocalisation for plasma FAD and PCYOX1 protein (reads about 16 GB of
# parquet). Submit from the repository root: sbatch --wait analysis/pcyox1-plasma-fad/01_ot.sbatch
set -euo pipefail
PY="${BB_PYTHON:-python3}"
"$PY" analysis/pcyox1-plasma-fad/01_ot.py
