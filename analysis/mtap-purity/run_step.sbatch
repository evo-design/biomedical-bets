#!/bin/bash
# Optional: run the extraction and the gene scan as one SLURM job (run_all.sh does this when USE_SLURM=1).
# Submit from the repository root. Set BB_PYTHON to the interpreter of an environment with the packages in README.md.
#SBATCH --job-name=bb_mtap-purity_extract
# The partition names are specific to our cluster; change them for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
${BB_PYTHON:-python3} -u analysis/mtap-purity/01_extract_tcga.py
${BB_PYTHON:-python3} -u analysis/mtap-purity/02_gene_scan.py
