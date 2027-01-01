#!/bin/bash
#SBATCH --job-name=bb_tp53-h214q_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/tp53-h214q/01_compute.sbatch
# Step 01 aligns 1,492 ortholog proteins to human p53 (under a minute); step 02 reads the MaveDB, ClinVar, and
# cancerhotspots files (seconds). Needs pandas with xlrd (for hotspots_v2.xls) and Biopython.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd analysis/tp53-h214q
${BB_PYTHON:-python3} 01_orthologs.py
${BB_PYTHON:-python3} 02_function.py
