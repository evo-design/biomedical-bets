#!/usr/bin/env bash
# Run the whole scara5-tenascin analysis from the repository root.
#   bash analysis/scara5-tenascin/run_all.sh all       # downloads (cached), steps 1-3, numbers, figure
#   bash analysis/scara5-tenascin/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step is light (seconds, one core, under 1 GB), so nothing is sent to SLURM. With an empty download cache the
# remote tabix reads in fetch_data.sh take a few minutes.
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, numpy, scipy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/scara5-tenascin
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh         # GWAS Catalog windows and records, GTEx, Ensembl (cached)
    $PY -I $A/01_plasma.py        # UKB-PPP allelic series, dose-response ratios, coloc, locus table
    $PY -I $A/02_replication.py   # other platforms and cerebrospinal fluid; cataloged Fenland and AGES rows
    $PY -I $A/03_annot.py         # GTEx eQTLs, LD, genes
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/04_numbers.py
$PY -I $A/05_fig1.py
