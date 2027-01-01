#!/bin/bash
#SBATCH --job-name=bb_tmsb10-guide-hmgcr_remote
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Remote reads of the CD4 T-cell pseudobulk and Jurkat single cells (HTTP range requests; cached outputs).
# Submit from the repository root: sbatch analysis/tmsb10-guide-hmgcr/remote.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
${BB_PYTHON:-python3} -I analysis/tmsb10-guide-hmgcr/01_remote_extract.py
