#!/usr/bin/env bash
# Run the whole trim10-reticulocyte-direction analysis from the repository root.
#   bash analysis/trim10-reticulocyte-direction/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/trim10-reticulocyte-direction/run_all.sh figures   # numbers.json and figure from the existing results/
# Every step runs in seconds on one core, so there are no SLURM steps. Set BB_PYTHON to choose the interpreter
# (default python3; needs numpy, pandas, scipy, matplotlib and, for the download, pysam).
set -euo pipefail
stage="${1:-all}"
A=analysis/trim10-reticulocyte-direction
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_table2.py
    $PY $A/02_burden.py
    $PY $A/03_variants.py
    $PY $A/04_mice.py
    $PY $A/05_mhc.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_numbers.py
$PY $A/09_fig1.py
