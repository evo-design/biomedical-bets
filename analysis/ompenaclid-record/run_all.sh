#!/usr/bin/env bash
# Run the whole ompenaclid-record analysis from the repository root.
#   bash analysis/ompenaclid-record/run_all.sh all       # download (cached), tests, enumeration, numbers.json, figure
#   bash analysis/ompenaclid-record/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step is light (one core, seconds), so nothing is submitted to SLURM. Set BB_PYTHON to choose the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/ompenaclid-record
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_tests.py > /dev/null      # results/tests.json, results/record_extract.tsv
    $PY $A/02_km_enum.py > /dev/null    # results/km_enum.json, results/km_histories.tsv (about 15 s)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
