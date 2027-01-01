#!/bin/bash
#SBATCH --job-name=bb_cd80-myeloid-3p21_fetch
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_cd80-myeloid-3p21_fetch_%j.log
# Downloads (cached) for analysis/cd80-myeloid-3p21; run from the repository root:
#   sbatch analysis/cd80-myeloid-3p21/fetch.sbatch
set -euo pipefail
bash analysis/cd80-myeloid-3p21/fetch_data.sh
