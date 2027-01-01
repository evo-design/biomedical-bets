#!/usr/bin/env bash
# Run the whole enpep-blood-pressure analysis from the repository root.
#   bash analysis/enpep-blood-pressure/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/enpep-blood-pressure/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step runs in seconds on a workstation, so there are no SLURM steps. Set BB_PYTHON to choose the interpreter
# (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
A=analysis/enpep-blood-pressure
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_sumstats.py
    $PY $A/02_public_rows.py
    $PY $A/03_gtex.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_numbers.py
$PY $A/09_fig1.py
$PY $A/10_fig2.py
