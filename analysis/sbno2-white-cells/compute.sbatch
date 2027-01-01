#!/bin/bash
#SBATCH --job-name=bb_sbno2-white-cells_null
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=data/logs/bb_sbno2-white-cells_null_%j.log
# Step 3 of analysis/sbno2-white-cells: genome-wide FinnGen null (reads the 491 MB white-cell summary file once;
# about 2 minutes, under 2 GB). Submitted from the repository root by run_all.sh.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
$PY -I analysis/sbno2-white-cells/03_finngen_null.py
