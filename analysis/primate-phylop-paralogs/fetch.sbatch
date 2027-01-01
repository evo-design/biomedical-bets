#!/bin/bash
# Run fetch_data.sh in one SLURM job (about 26 GB of bigWig downloads when no cached copy exists). From the repository root:
#   sbatch --wait analysis/primate-phylop-paralogs/fetch.sbatch
#SBATCH --job-name=bb_primate-phylop-paralogs_fetch
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --time=06:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
bash analysis/primate-phylop-paralogs/fetch_data.sh
