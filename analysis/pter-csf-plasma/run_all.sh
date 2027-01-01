#!/usr/bin/env bash
# Run the pter-csf-plasma analysis from the repository root.
#   bash analysis/pter-csf-plasma/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/pter-csf-plasma/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 0.5 GB, about a minute in total after downloads), so nothing goes through SLURM.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/pter-csf-plasma
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_panel.py        # 1000 Genomes European haplotypes, background proxy, marker LD
    $PY $A/02_lookups.py      # marker effects in every study, METSIM, curated GWAS Catalog rows
    $PY $A/03_joint.py        # joint effects of the two backgrounds and rs1055338
    $PY $A/04_regional.py     # CSF against plasma across the region
    $PY $A/05_coloc.py        # colocalisation with controls
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py
$PY $A/07_fig1.py
$PY $A/08_fig2.py
