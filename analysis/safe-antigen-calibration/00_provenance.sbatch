#!/bin/bash
#SBATCH --job-name=bb_safe-antigen-calibration_prov
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Provenance step (run once; not part of run_all.sh). Submit from the repository root:
#   CXG_SNAPSHOT=/path/to/h5ads BB_CENSUS_PYTHON=/path/to/python sbatch analysis/safe-antigen-calibration/00_provenance.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
${BB_CENSUS_PYTHON:-python3} -I analysis/safe-antigen-calibration/00_provenance.py "$CXG_SNAPSHOT"
