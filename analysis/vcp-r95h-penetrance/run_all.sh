#!/usr/bin/env bash
# Run the whole vcp-r95h-penetrance analysis from the repository root.
#   bash analysis/vcp-r95h-penetrance/run_all.sh all       # downloads (cached), alignments, numbers.json, figure 1
#   bash analysis/vcp-r95h-penetrance/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Every step is light (about 1 minute on one core in total). Set BB_PYTHON to choose the interpreter (default python3;
# it needs biopython, pandas, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/vcp-r95h-penetrance
PY="${BB_PYTHON:-python3}"
mkdir -p $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_orthologs.py
    $PY $A/02_gnomad_clinvar.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
