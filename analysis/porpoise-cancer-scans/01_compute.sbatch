#!/bin/bash
#SBATCH --job-name=bb_porpoise-cancer-scans_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/porpoise-cancer-scans/01_compute.sbatch
# Step 01 parses the TOGA tables (about five minutes, mostly reading files); step 02 runs the scans, the
# leave-one-out refits, 1,000 null traits, and the count model (about half an hour on 4 cores, under 4 GB).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd analysis/porpoise-cancer-scans
${BB_PYTHON:-python3} 01_build.py
${BB_PYTHON:-python3} 02_scan.py
