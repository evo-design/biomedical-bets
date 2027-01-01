#!/usr/bin/env bash
# Run the whole pnpla3-b6-exon analysis from the repository root.
#   bash analysis/pnpla3-b6-exon/run_all.sh all       # downloads (cached), every step, numbers.json, figure 1
#   bash analysis/pnpla3-b6-exon/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Every step reads a few MB and runs in a few minutes on one core (sequence alignments of 20 gene regions with
# Biopython), so there are no SLURM steps. Set BB_PYTHON to choose the interpreter (default python3; needs Biopython,
# matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/pnpla3-b6-exon
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_locus.py > /dev/null
    $PY $A/02_records.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
