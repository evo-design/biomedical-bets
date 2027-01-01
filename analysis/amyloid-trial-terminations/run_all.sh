#!/usr/bin/env bash
# Run the whole amyloid-trial-terminations analysis from the repository root.
#   bash analysis/amyloid-trial-terminations/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/amyloid-trial-terminations/run_all.sh figures   # numbers.json and the figures from existing results/
# The whole run takes about three minutes on one core and under 1 GB of memory, so every step runs in the calling
# shell (no SLURM job is needed). Set BB_PYTHON to choose the interpreter (default python3). Scripts that read
# downloaded registry records run with -I (isolated mode). Random draws (programme bootstrap, label shuffling) use
# fixed seeds. Input read by step 03: stop_reason_review.tsv (a reading of every class termination by a large language
# model, Claude Opus 5.5, Anthropic).
set -euo pipefail
stage="${1:-all}"
A=analysis/amyloid-trial-terminations
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY -I $A/02_build_frame.py
    $PY -I $A/03_stop_reasons.py
    $PY -I $A/04_tests.py
    $PY -I $A/05_recall.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/06_numbers.py
$PY -I $A/07_fig1.py
$PY -I $A/07_fig2.py
