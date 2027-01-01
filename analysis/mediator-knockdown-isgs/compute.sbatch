#!/bin/bash
#SBATCH --job-name=bb_mediator-knockdown-isgs_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# The two steps that read the large differential-expression tables, chained in one job:
#   01  the X-Atlas/Orion HCT116 table, every row (3.4 GB, 102 million rows)
#   02  ISG rows of the HEK293T table and of the four essential-gene screens (3.0 GB)
# Submit from the repository root (run_all.sh does this with sbatch --wait).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
PY="${BB_PYTHON:-python3} -I"
A=analysis/mediator-knockdown-isgs
date
$PY $A/01_hct116.py
date
$PY $A/02_other_lines.py
date
