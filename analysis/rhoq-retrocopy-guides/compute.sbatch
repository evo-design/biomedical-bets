#!/bin/bash
# Compute step of analysis/rhoq-retrocopy-guides: genome alignments of the RHOQ mRNA (minimap2, four genomes), guide
# sites at the human copies, guide-level depletion from the DepMap log fold change files (about 5 GB), and the
# gene-level and mouse tables. Submitted by run_all.sh from the repository root (8 cores, up to 40 GB, about 40 minutes).
#SBATCH --job-name=bb_rhoq-retrocopy-guides_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_rhoq-retrocopy-guides_compute_%j.log
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/rhoq-retrocopy-guides
$PY $A/01_copies.py
$PY $A/02_guides.py
$PY $A/03_gene_level.py
