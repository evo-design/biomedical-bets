#!/bin/bash
#SBATCH --job-name=bb_postmenopausal-ovary-genes_extract
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/postmenopausal-ovary-genes/01_extract.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR/analysis/postmenopausal-ovary-genes"
${BB_PYTHON:-python3} 01_extract.py
