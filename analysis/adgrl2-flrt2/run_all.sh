#!/usr/bin/env bash
# Run the whole adgrl2-flrt2 analysis from the repository root.
#   bash analysis/adgrl2-flrt2/run_all.sh all       # downloads (cached), steps 1-3, numbers, figure
#   bash analysis/adgrl2-flrt2/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step is light (seconds, one core, under 1 GB), so nothing is sent to SLURM. With an empty download cache the
# remote reads in fetch_data.sh take about ten minutes.
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, numpy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/adgrl2-flrt2
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh        # GWAS Catalog files and records, GTEx, Ensembl (cached)
    $PY -I $A/01_plasma.py       # UKB-PPP and Greek-cohort Olink FLRT2 at rs3748770 and other loci; locus table
    $PY -I $A/02_somascan.py     # SomaScan FLRT2, FLRT1, FLRT3, the latrophilin aptamer, and CSF; meta-analysis
    $PY -I $A/03_annot.py        # GTEx eQTLs, genes near the variant, the ADGRL2 TSS, LD
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/04_numbers.py
$PY -I $A/05_fig1.py
