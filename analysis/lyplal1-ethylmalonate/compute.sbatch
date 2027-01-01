#!/bin/bash
#SBATCH --job-name=bb_lyplal1-ethylmalonate_compute
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/lyplal1-ethylmalonate/compute.sbatch
# Runs steps 01 to 04 in order (about 5 minutes; step 02b reads the GWAS Catalog association table, 755 MB unzipped from a 74 MB zip).
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
A=analysis/lyplal1-ethylmalonate
PY="${BB_PYTHON:-python3}"
$PY $A/01_locus.py
$PY $A/02_eqtl.py
$PY $A/02b_gwascat.py
$PY $A/03_coloc.py
$PY $A/04_pqtl.py
