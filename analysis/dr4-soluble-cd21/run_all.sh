#!/usr/bin/env bash
# Run the whole dr4-soluble-cd21 analysis from the repository root.
#   bash analysis/dr4-soluble-cd21/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/dr4-soluble-cd21/run_all.sh figures   # numbers.json and both figures from the existing results/
# Every step is single-core and light (under 1 GB of memory); the slowest, 03_dr4_tags.py, reads the 1000 Genomes MHC
# genotypes in a few minutes, so nothing is sent to SLURM. BB_PYTHON chooses the interpreter (default python3, with
# pandas, scipy and matplotlib); TABIX and BGZIP the htslib tools used by fetch_data.sh (default: on PATH).
set -euo pipefail
stage="${1:-all}"
A=analysis/dr4-soluble-cd21
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_krishna.py          # Olink HLA-pQTL rows for CR2 and DR4-led proteins (Krishna et al. 2024)
    $PY $A/02_drb1_residues.py    # which DRB1 alleles carry the lead residues (IPD-IMGT/HLA 3.66.0)
    $PY $A/03_dr4_tags.py         # SNP correlation with DR4 in 1000 Genomes Europeans
    $PY $A/04_xplat.py            # DR4 and CD21 in Fenland, plasma and CSF SomaScan, and mass spectrometry
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
$PY $A/07_fig2.py
