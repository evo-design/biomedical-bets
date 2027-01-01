#!/usr/bin/env bash
# Run the whole mrc1-glycoprotein-hub analysis from the repository root.
#   bash analysis/mrc1-glycoprotein-hub/run_all.sh all       # downloads (cached), catalog extract, sets, analysis, numbers, figure
#   bash analysis/mrc1-glycoprotein-hub/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step is light (under a minute, one core, under 1 GB), so nothing is sent to SLURM.
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
S=mrc1-glycoprotein-hub
A=analysis/$S
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
DL="${BB_DATA:-data}/$S/dl"
case "$stage" in
  all)
    bash $A/fetch_data.sh static                      # GWAS Catalog release, UniProt, Ensembl, GTEx (cached)
    mkdir -p $A/results
    $PY -I $A/catalog.py "$DL/gwascat" $A/results     # UK Biobank Olink studies; curated Olink and INTERVAL rows (~1 min)
    $PY -I $A/01_sets.py                              # hub proteins, panel, MRC1-region rows, windows to read
    bash $A/fetch_data.sh rows                        # 9 summary-statistics windows (cached)
    $PY -I $A/02_analysis.py                          # annotation enrichment, region variants, point rows, frequencies
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/03_numbers.py
$PY -I $A/04_fig1.py
