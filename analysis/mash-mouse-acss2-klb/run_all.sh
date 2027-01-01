#!/usr/bin/env bash
# Run the whole mash-mouse-acss2-klb analysis from the repository root.
#   bash analysis/mash-mouse-acss2-klb/run_all.sh all       # fetch (cached), DE, meta/checks, numbers.json, fig1
#   bash analysis/mash-mouse-acss2-klb/run_all.sh figures   # numbers.json and fig1 from existing results/
# Runs on a single core in about 2 minutes (<1.2 GB RAM). Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/mash-mouse-acss2-klb
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "$A/results"
case "$stage" in
  all)
    bash "$A/fetch_data.sh" > /dev/null
    (cd "$A" && "$PY" 01_de_cohorts.py > /dev/null && "$PY" 02_meta_and_checks.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd "$A" && "$PY" 03_numbers.py > /dev/null && "$PY" 04_fig1.py > /dev/null)
