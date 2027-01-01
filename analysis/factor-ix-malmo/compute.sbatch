#!/bin/bash
#SBATCH --job-name=bb_factor-ix-malmo_extract
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/bb_factor-ix-malmo_extract_%j.log
# Step 1 of analysis/factor-ix-malmo: factor IX rows of the 144 MB Eldjarn workbook and the needed rows of the
# 4.3 GB Open Targets 26.12 credible-set tables (about 1 minute). Submitted from the repository root by run_all.sh.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/factor-ix-malmo
$PY -I $A/01_extract.py
