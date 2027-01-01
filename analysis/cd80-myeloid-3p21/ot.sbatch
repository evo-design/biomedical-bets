#!/bin/bash
#SBATCH --job-name=bb_cd80-myeloid-3p21_ot
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_cd80-myeloid-3p21_ot_%j.log
# Open Targets 26.12 credible sets containing rs758800 (downloads about 4.8 GB unless OT_MIRROR is set); run from the
# repository root: sbatch analysis/cd80-myeloid-3p21/ot.sbatch
set -euo pipefail
"${BB_PYTHON:-python3}" analysis/cd80-myeloid-3p21/00_fetch_ot.py
