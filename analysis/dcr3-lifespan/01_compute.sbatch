#!/bin/bash
#SBATCH --job-name=bb_dcr3-lifespan_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/dcr3-lifespan/01_compute.sbatch
# Steps 01 (parse TOGA), 02 (species table), 03 (genome-wide loss scan with 1,000 simulated traits, for the
# genome-wide rank and empirical q of TNFRSF6B) and 04 (TNFRSF6B models, loss events, zoo data).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
A=analysis/dcr3-lifespan
PY="${BB_PYTHON:-python3}"
cd $A
$PY 01_parse_toga.py
$PY 02_species.py
$PY 03_scan.py 1000 16 primary,u1
$PY 04_tnfrsf6b.py
