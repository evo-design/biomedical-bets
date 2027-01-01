#!/bin/bash
#SBATCH --job-name=bb_rhineland-pi-loci_steps
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_rhineland-pi-loci_steps_%j.log
# Steps 1-4 of the analysis, submitted from the repository root by run_all.sh (sbatch --wait). Step 1 reads about
# 17 GB of Open Targets parquet; steps 2-4 read cached HTTP responses (or fetch them once) and write results/.
set -euo pipefail
cd analysis/rhineland-pi-loci
PY="${BB_PYTHON:-python3}"
"$PY" 01_ot_extract.py
"$PY" 02_sets.py
"$PY" 03_ebi_reads.py
"$PY" 04_analyze.py
