#!/usr/bin/env bash
# Run the whole slfn14-truncations analysis from the repository root.
#   bash analysis/slfn14-truncations/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/slfn14-truncations/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step runs in seconds on one core, so there are no SLURM steps. Set BB_PYTHON to choose the interpreter
# (default python3; needs numpy, scipy, pandas, pysam and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/slfn14-truncations
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_burden.py
    $PY $A/02_allelic_series.py
    $PY $A/03_linkage_lastexon.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
