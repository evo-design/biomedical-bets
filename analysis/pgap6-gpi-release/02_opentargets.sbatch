#!/bin/bash
#SBATCH --job-name=bb_pgap6-gpi-release_ot
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_pgap6-gpi-release_ot_%j.log
# Open Targets 26.12 extraction around PGAP6 (02_opentargets.py). Submit from the repository root.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
"$PY" -I analysis/pgap6-gpi-release/02_opentargets.py
