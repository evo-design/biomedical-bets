#!/bin/bash
#SBATCH --job-name=bb_myh10-myh9_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/myh10-myh9/01_compute.sbatch [all|extract|02|03]
# "all" (default) runs steps 01 (extraction from the large public matrices), 02 (DepMap) and 03 (other screens);
# "extract", "02" or "03" runs that step alone.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
A=analysis/myh10-myh9
PY=${BB_PYTHON:-python3}
stage="${1:-all}"
case "$stage" in all|extract) $PY $A/01_extract.py ;; esac
case "$stage" in all|02) $PY $A/02_depmap.py ;; esac
case "$stage" in all|03) $PY $A/03_external.py ;; esac
