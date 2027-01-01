#!/usr/bin/env bash
# Run the whole icam1-tonsil analysis from the repository root.
#   bash analysis/icam1-tonsil/run_all.sh all       # downloads (cached), analysis, numbers.json, figure
#   bash analysis/icam1-tonsil/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step is light (one core, a few minutes for the 360 MB burden file, under 3 GB), so nothing is sent to SLURM.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/icam1-tonsil
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_analysis.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/02_numbers.py
$PY $A/03_fig1.py
