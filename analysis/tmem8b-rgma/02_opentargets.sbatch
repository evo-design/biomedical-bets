#!/bin/bash
#SBATCH --job-name=bb_tmem8b-rgma_ot
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_tmem8b-rgma_ot_%j.log
# Open Targets 26.12 extraction at the TMEM8B locus (02_opentargets.py). Submit from the repository root.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
"$PY" -I analysis/tmem8b-rgma/02_opentargets.py
