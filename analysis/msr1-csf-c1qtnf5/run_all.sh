#!/usr/bin/env bash
# Run the whole msr1-csf-c1qtnf5 analysis from the repository root.
#   bash analysis/msr1-csf-c1qtnf5/run_all.sh all       # downloads (cached), catalog extract, sets, effects, numbers, figure
#   bash analysis/msr1-csf-c1qtnf5/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step is light (under a minute, one core, under 1 GB), so nothing is sent to SLURM.
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
S=msr1-csf-c1qtnf5
A=analysis/$S
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
DL="${BB_DATA:-data}/$S/dl"
case "$stage" in
  all)
    bash $A/fetch_data.sh static                      # GWAS Catalog release files (cached)
    mkdir -p $A/results
    $PY -I $A/catalog.py "$DL/gwascat" $A/results     # studies and curated associations of four publications (~1 min)
    $PY -I $A/01_sets.py                              # locus proteins, MSR1-region variants, windows to read
    bash $A/fetch_data.sh rows                        # MSR1-region rows of 33 summary-statistics files (cached)
    $PY -I $A/02_effects.py                           # plasma and CSF effects, allelic series
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/03_numbers.py
$PY -I $A/04_fig1.py
