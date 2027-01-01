#!/usr/bin/env bash
# Run the whole tmem174-urate analysis from the repository root.
#   bash analysis/tmem174-urate/run_all.sh all       # downloads (cached), lookups, numbers.json, figure
#   bash analysis/tmem174-urate/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step is light (one core, well under 1 GB, about a minute in all; the inputs are remote region queries and API
# calls), so no step needs a batch job. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/tmem174-urate
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY -I $A/01_lookups.py
    $PY -I $A/02_published.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/03_numbers.py
$PY -I $A/04_figures.py
