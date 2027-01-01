#!/bin/bash
#SBATCH --job-name=bb_cmtm6-cd27_fetch
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_cmtm6-cd27_fetch_%j.log
# Downloads (cached) for analysis/cmtm6-cd27; run from the repository root: sbatch --wait analysis/cmtm6-cd27/fetch.sbatch
set -euo pipefail
export PATH="$(dirname "${BB_PYTHON:-$(command -v python3)}"):$PATH"
bash analysis/cmtm6-cd27/fetch_data.sh
