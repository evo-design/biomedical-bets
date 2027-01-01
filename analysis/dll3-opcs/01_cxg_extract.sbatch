#!/bin/bash
#SBATCH --job-name=bb_dll3-opcs_cxg
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=data/logs/%x_%j.log
# Streams the counts of every CELLxGENE dataset in cellxgene_datasets.tsv (12 at a time), then pools the groups.
# Submit from the repository root: sbatch analysis/dll3-opcs/01_cxg_extract.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
${BB_PYTHON:-python3} analysis/dll3-opcs/01_cxg_extract.py 12
${BB_PYTHON:-python3} analysis/dll3-opcs/02_cxg_summary.py
