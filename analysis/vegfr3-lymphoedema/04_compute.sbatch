#!/bin/bash
#SBATCH --job-name=bb_vegfr3-lymphoedema_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/vegfr3-lymphoedema/04_compute.sbatch
# 1. Builds the deduplicated FAERS tables from the 56 quarterly zips (about 15 minutes with 8 workers; skipped when
#    ${BB_DATA:-data}/vegfr3-lymphoedema/faers/build_summary.json already exists).
# 2. Runs the FAERS disproportionality analysis (04_faers.py, one core, about 30 minutes, under 8 GB).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
PY="${BB_PYTHON:-python3}"
A=analysis/vegfr3-lymphoedema
$PY -I $A/01_build_faers.py --workers 8
$PY -I $A/04_faers.py
