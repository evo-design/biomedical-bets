#!/bin/bash
# Run compute steps of analysis/dlk1-human-beta on a compute node, in order.
#SBATCH --job-name=bb_dlk1-human-beta
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:45:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/dlk1-human-beta"
for s in "$@"; do
    echo "== $s $(date)"
    "${BB_PYTHON:-python3}" -u "$s"
done
echo "== finished $(date)"
