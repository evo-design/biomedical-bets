#!/usr/bin/env bash
# Run the whole bromotryptophan-txndc16 analysis from the repository root.
#   bash analysis/bromotryptophan-txndc16/run_all.sh all       # downloads (cached), steps 01-04, numbers.json, figures
#   bash analysis/bromotryptophan-txndc16/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 2 GB): the first download is network-bound (30-60 minutes; on a cluster it can
# be run as a job with `sbatch analysis/bromotryptophan-txndc16/compute.sbatch`); once cached, `all` needs about
# three minutes of CPU. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/bromotryptophan-txndc16
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_lookup.py
    $PY $A/02_coloc.py
    $PY $A/03_mr.py
    $PY $A/04_gtex.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
$PY $A/07_fig2.py
