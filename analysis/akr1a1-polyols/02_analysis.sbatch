#!/bin/bash
#SBATCH --job-name=bb_akr1a1-polyols_analysis
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/akr1a1-polyols/02_analysis.sbatch
# Steps 02-05 read only the downloads under DATA/akr1a1-polyols/dl/ and take about a minute in total.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
PY=${BB_PYTHON:-python3}
A=analysis/akr1a1-polyols
$PY $A/02_locus.py
$PY $A/03_metabolome.py
$PY $A/04_catalog.py
$PY $A/05_gtex_vep.py
