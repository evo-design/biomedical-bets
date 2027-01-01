#!/usr/bin/env bash
# Run the whole dr3-lysosomal-proteins analysis from the repository root.
#   bash analysis/dr3-lysosomal-proteins/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/dr3-lysosomal-proteins/run_all.sh figures   # numbers.json and both figures from the existing results/
# Every step is single-core and light (under 2 GB of memory); the slowest, 03_dr3_tags.py, reads the 1000 Genomes MHC
# genotypes in a few minutes, so nothing is sent to SLURM. BB_PYTHON chooses the interpreter (default python3, with
# pandas, numpy, requests and matplotlib); TABIX and BGZIP the htslib tools used by fetch_data.sh (default: on PATH).
set -euo pipefail
stage="${1:-all}"
A=analysis/dr3-lysosomal-proteins
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_krishna.py          # Olink HLA-pQTL rows of the lysosome-pathway proteins (Krishna et al. 2024)
    $PY $A/02_drb1_residues.py    # which DRB1 alleles carry asparagine 77 (IPD-IMGT/HLA 3.66.0), and their frequency
    $PY $A/03_dr3_tags.py         # SNP correlation with DR3 in 1000 Genomes Europeans
    $PY $A/04_somascan.py         # AGES, INTERVAL and Fenland SomaScan: MHC signals, DR3 tag, z-profile correlations
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
$PY $A/07_fig2.py
