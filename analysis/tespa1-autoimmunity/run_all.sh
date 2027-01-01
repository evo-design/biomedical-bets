#!/usr/bin/env bash
# Run the whole tespa1-autoimmunity analysis from the repository root.
#   bash analysis/tespa1-autoimmunity/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/tespa1-autoimmunity/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step runs in under a minute on one core with less than 2 GB of memory, so there are no SLURM steps.
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
A=analysis/tespa1-autoimmunity
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p $A/results
    $PY $A/01_locus.py
    $PY $A/02_conditional.py
    $PY $A/03_coloc.py
    $PY $A/04_phewas.py
    $PY $A/05_genes.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py
$PY $A/07_fig1.py
$PY $A/08_fig2.py
