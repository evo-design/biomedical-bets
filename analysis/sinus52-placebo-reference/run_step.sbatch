#!/bin/bash
#SBATCH --job-name=bb_sinus52-placebo-reference_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_sinus52-placebo-reference_compute_%j.log
# Compute steps of sinus52-placebo-reference, run from the repository root (about 5 minutes on one core, under 2 GB).
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
A=analysis/sinus52-placebo-reference
PY="${BB_PYTHON:-python3}"
RS="${BB_RSCRIPT:-Rscript}"
$PY $A/01_identity.py
$PY $A/02_sex_identity.py
$RS $A/03_limma.R "${BB_DATA:-data}/sinus52-placebo-reference/work" $A/results
$PY $A/04_external.py
$PY $A/05_controls.py
