#!/bin/bash
#SBATCH --job-name=bb_safe-antigen-calibration_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=26
#SBATCH --mem=160G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Streams the counts of every CELLxGENE dataset (16 at a time) while the HPA read-count rows are extracted
# (8 tissues at a time), then runs both calibrations and queries the Census 2025-11-08 release for the GPRC5D
# sensitivity (set BB_CENSUS_PYTHON to an interpreter with cellxgene_census). Submit from the repository root:
#   sbatch analysis/safe-antigen-calibration/compute.sbatch
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
A=analysis/safe-antigen-calibration
PY="${BB_PYTHON:-python3}"
bash $A/fetch_data.sh
date
$PY $A/01_cxg_extract.py 16 & p1=$!
bash $A/02_hpa_extract.sh 8 & p2=$!
wait $p2
date
$PY $A/03_hpa_test.py
wait $p1
date
$PY $A/04_cxg_summary.py
date
# GPRC5D site in the Census 2025-11-08 release (network; needs cellxgene_census)
${BB_CENSUS_PYTHON:-$PY} -I $A/04b_census_gprc5d.py
date
