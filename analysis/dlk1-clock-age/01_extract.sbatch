#!/bin/bash
#SBATCH --job-name=bb_dlk1-clock-age_extract
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_dlk1-clock-age_extract_%j.out
# Steps 1-2 of analysis/dlk1-clock-age: Open Targets 26.12 credible sets and colocalisations, then the Timmers 2019
# parental-lifespan rows at those variants. Submit from the repository root:
#   sbatch --wait analysis/dlk1-clock-age/01_extract.sbatch
set -euo pipefail
"${BB_PYTHON:-python3}" analysis/dlk1-clock-age/01_extract_ot.py
"${BB_PYTHON:-python3}" analysis/dlk1-clock-age/02_timmers.py
