#!/bin/bash
#SBATCH --job-name=bb_aoc3-diabetes-linkage_extract
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/bb_aoc3-diabetes-linkage_extract_%j.log
# Step 1 of analysis/aoc3-diabetes-linkage: the needed rows of the Open Targets 26.12 credible-set and
# colocalisation tables (about 16 GB of parquet). Submitted from the repository root by run_all.sh.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/aoc3-diabetes-linkage
$PY -I $A/01_extract.py
