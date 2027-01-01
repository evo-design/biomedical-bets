#!/usr/bin/env bash
# Run the whole plod2-osteoarthritis analysis from the repository root.
#   bash analysis/plod2-osteoarthritis/run_all.sh all       # downloads (cached), analysis steps, numbers.json, figures
#   bash analysis/plod2-osteoarthritis/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is light (one core, under 1 GB, about 3 minutes in all; most of it is streaming the 360 MB FinnGen
# loss-of-function file), so no step needs a batch job. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/plod2-osteoarthritis
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY -I $A/01_finngen_lof.py
    $PY -I $A/02_region.py
    $PY -I $A/03_ukb.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/04_numbers.py
$PY -I $A/05_figures.py
