#!/bin/bash
#SBATCH --job-name=bb_ltr10f-colonocytes_count
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=10
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root:
#   sbatch analysis/ltr10f-colonocytes/03_count.sbatch DATASET [DATASET ...] SHARD N_SHARDS
# Libraries already counted are skipped (outputs are written atomically), so a requeued job resumes.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
args=("$@")
n=${#args[@]}
shard=${args[$((n-2))]}
nshard=${args[$((n-1))]}
for ds in "${args[@]:0:$((n-2))}"; do
  ${BB_PYTHON:-python3} analysis/ltr10f-colonocytes/03_count.py "$ds" "${SLURM_CPUS_PER_TASK:-4}" "$shard" "$nshard"
done
