#!/bin/bash
#SBATCH --job-name=bb_naprt-imidazoleacetate_ot
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_naprt-imidazoleacetate_ot_%j.log
# Open Targets credible-set step (reads about 4.4 GB of parquet). Submitted from the repository root by run_all.sh.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
"$PY" analysis/naprt-imidazoleacetate/02_ot.py
