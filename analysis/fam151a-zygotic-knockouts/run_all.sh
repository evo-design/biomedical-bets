#!/usr/bin/env bash
# Run the whole fam151a-zygotic-knockouts analysis from the repository root.
#   bash analysis/fam151a-zygotic-knockouts/run_all.sh all       # downloads (cached), analysis steps, numbers.json, figure
#   bash analysis/fam151a-zygotic-knockouts/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step is light (one core, a few GB of memory at most, about a minute once the inputs are cached), so no step
# needs a batch job. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/fam151a-zygotic-knockouts
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY -I $A/01_zga.py
    $PY -I $A/02_gnomad.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/03_numbers.py
$PY -I $A/04_fig1.py
