#!/usr/bin/env bash
# Run the whole or5m3-pineapple analysis from the repository root.
#   bash analysis/or5m3-pineapple/run_all.sh all       # downloads (cached), steps 1-3, numbers, figures
#   bash analysis/or5m3-pineapple/run_all.sh figures   # numbers.json and the figures from existing results/
# Every step is light (under two minutes, one core, under 2 GB of memory), so nothing is sent to SLURM.
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
A=analysis/or5m3-pineapple
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh                                      # public inputs (cached; about 40 MB)
    rm -f "${BB_DATA:-data}/or5m3-pineapple/work/haps.npz"     # rebuild the haplotype matrix from the VCF
    $PY -I $A/01_haplotypes.py   # 1000 Genomes haplotypes: union r2, lead sub-haplotypes, coding tags (about 2 min)
    $PY -I $A/02_forster.py      # odor identification: 13 traits, joint and conditional tests, models (seconds)
    $PY -I $A/03_ukb.py          # UK Biobank coffee intake and strawberry liking (seconds)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/08_numbers.py
$PY -I $A/09_fig1.py
$PY -I $A/10_fig2.py
