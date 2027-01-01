#!/bin/bash
#SBATCH --job-name=bb_kyat3-hmtb_fetch
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=data/logs/bb_kyat3-hmtb_fetch_%j.log
# Network-bound download step (fetch_data.sh); submit from the repository root.
set -euo pipefail
export BB_PYTHON="${BB_PYTHON:-python3}"
bash analysis/kyat3-hmtb/fetch_data.sh
