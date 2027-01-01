#!/usr/bin/env bash
# Run the fignl1-nbn-mouse analysis from the repository root.
#   bash analysis/fignl1-nbn-mouse/run_all.sh all       # cached inputs, screen scaling, numbers, figure
#   bash analysis/fignl1-nbn-mouse/run_all.sh figures   # numbers.json and figure from existing results/
set -euo pipefail
stage="${1:-all}"
A=analysis/fignl1-nbn-mouse
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash "$A/fetch_data.sh"
    (cd "$A" && "$PY" 01_screens.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd "$A" && "$PY" 02_numbers.py && "$PY" 03_figures.py)
