#!/usr/bin/env bash
# Run the whole dsc3-preimplantation-lethality analysis from the repository root.
#   bash analysis/dsc3-preimplantation-lethality/run_all.sh all       # downloads (cached), analysis steps, numbers.json, figure
#   bash analysis/dsc3-preimplantation-lethality/run_all.sh figures   # numbers.json and the figure from the existing results/
# Every step is light (one core, well under 1 GB, under a minute once the inputs are cached), so no step
# needs a batch job. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/dsc3-preimplantation-lethality
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY -I $A/01_mouse.py
    $PY -I $A/02_gnomad.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/03_numbers.py
$PY -I $A/04_fig1.py
