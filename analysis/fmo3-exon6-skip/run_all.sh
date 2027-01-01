#!/usr/bin/env bash
# Run the whole fmo3-exon6-skip analysis from the repository root.
#   bash analysis/fmo3-exon6-skip/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/fmo3-exon6-skip/run_all.sh figures   # numbers.json and both figures from the existing results/
# Every step is light (each under about a minute on one core and under 1 GB of memory; 04 streams the 1.1 GB srav3h
# sample table), so all steps run in the calling shell. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/fmo3-exon6-skip
PY="${BB_PYTHON:-python3}"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_fetch_junctions.py)   # Snaptron web API (cached)
    (cd $A && $PY 02_gtex.py > /dev/null)
    (cd $A && $PY 03_tcga.py > /dev/null)
    (cd $A && $PY 04_sra.py > /dev/null)
    (cd $A && $PY 05_frame.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 06_numbers.py > /dev/null)
(cd $A && $PY 07_fig1.py)
(cd $A && $PY 08_fig2.py)
