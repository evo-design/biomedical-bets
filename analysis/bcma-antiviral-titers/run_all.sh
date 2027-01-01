#!/usr/bin/env bash
# Run the full bcma-antiviral-titers analysis from the repository root.
#   bash analysis/bcma-antiviral-titers/run_all.sh all       # verify/fetch source data, analyze, numbers.json, fig1
#   bash analysis/bcma-antiviral-titers/run_all.sh figures   # numbers.json and fig1 from existing results/
# Every step reads one small workbook and finishes in seconds on one core.
set -euo pipefail
stage="${1:-all}"
A=analysis/bcma-antiviral-titers
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "$A/results"
case "$stage" in
  all)
    bash "$A/fetch_data.sh" > /dev/null
    (cd "$A" && "$PY" 01_analyze_hicar.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd "$A" && "$PY" 02_numbers.py > /dev/null && "$PY" 03_fig1.py > /dev/null)
