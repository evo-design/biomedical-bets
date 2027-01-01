#!/bin/bash
#SBATCH --job-name=bb_gdap2-retromer_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/bb_gdap2-retromer_compute_%j.log
# Compute steps 1-3 of analysis/gdap2-retromer (submitted from the repository root by run_all.sh; a few minutes,
# mostly reading the two large workbooks).
set -euo pipefail
PY="${BB_PYTHON:-python3}"
$PY -I analysis/gdap2-retromer/01_tables.py
$PY -I analysis/gdap2-retromer/02_daly.py
$PY -I analysis/gdap2-retromer/03_pal.py
