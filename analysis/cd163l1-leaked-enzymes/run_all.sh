#!/usr/bin/env bash
# Run the whole cd163l1-leaked-enzymes analysis from the repository root.
#   bash analysis/cd163l1-leaked-enzymes/run_all.sh all       # downloads (cached), steps 1-3, numbers, figure
#   bash analysis/cd163l1-leaked-enzymes/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step is light (seconds, one core, under 0.5 GB), so nothing is sent to SLURM. With an empty download cache the
# remote reads in fetch_data.sh take a few minutes (longer when the EBI FTP server refuses connections).
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
A=analysis/cd163l1-leaked-enzymes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh             # UniProt, Ensembl, GWAS Catalog, Pan-UKB rows, UK Biobank Olink rows (cached)
    $PY -I $A/01_olink.py             # UK Biobank Olink effects of the haplotype on ten proteins (seconds)
    $PY -I $A/02_catalog.py           # catalogued associations on the haplotype in other cohorts (seconds)
    $PY -I $A/03_panukb.py            # Pan-UKB serum AST, ALT, GGT, and ALP (seconds)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/08_numbers.py
$PY -I $A/09_fig1.py
