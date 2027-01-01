#!/usr/bin/env bash
# Run the whole myl7-heart-rate analysis from the repository root.
#   bash analysis/myl7-heart-rate/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/myl7-heart-rate/run_all.sh figures   # numbers.json and figures from the existing results/
# The LD and conditional step is submitted with sbatch --wait. BB_PYTHON chooses the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/myl7-heart-rate
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/02_ld_cond.sbatch          # 02_ld_extract.py, 03_cond_coloc.py
    (cd $A && $PY 01_lookups.py > /dev/null)
    (cd $A && $PY 04_gene_level.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null)
(cd $A && $PY 06_fig1.py)
(cd $A && $PY 07_fig2.py)
