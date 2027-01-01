#!/bin/bash
#SBATCH --job-name=bb_akr1a1-polyols_fetch
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/akr1a1-polyols/01_fetch.sbatch
# Downloads are cached, so a requeued or repeated run only fetches what is missing.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
bash analysis/akr1a1-polyols/fetch_data.sh
