#!/bin/bash
# Run step 03 (junction k-mer counting from SRA) in one SLURM job. Submit from the repository root:
#   sbatch --wait --job-name=bb_metformin-insr-muscle_count analysis/metformin-insr-muscle/run_count.sbatch
# About 2 to 3 hours with 12 runs at a time; finished runs are skipped if the job is requeued.
#SBATCH --job-name=bb_metformin-insr-muscle_count
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=10:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
bash analysis/metformin-insr-muscle/03_count_kmers.sh
