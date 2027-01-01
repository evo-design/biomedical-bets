#!/bin/bash
#SBATCH --job-name=bb_cpz-sod3-tail_steps
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/bb_cpz-sod3-tail_steps_%j.log
# Steps 01-02 of cpz-sod3-tail (GWAS Catalog stream, about 3 minutes; Open Targets scan, about 15 minutes).
# Submitted by run_all.sh from the repository root with BB_PYTHON exported.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
cd analysis/cpz-sod3-tail
"$PY" 01_catalog.py
"$PY" 02_opentargets.py
