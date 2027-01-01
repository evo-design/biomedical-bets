#!/bin/bash
#SBATCH --job-name=bb_tspan14-type1-proteins_steps
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/bb_tspan14-type1-proteins_steps_%j.log
# Steps 01-02 of tspan14-type1-proteins (GWAS Catalog stream and hotspot scan, about 5 minutes; Open Targets scan,
# about 15 minutes). Submitted by run_all.sh from the repository root with BB_PYTHON exported.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
cd analysis/tspan14-type1-proteins
"$PY" 01_hotspots.py
"$PY" 02_opentargets.py
