#!/usr/bin/env bash
# Run the whole hhla2-tmigd2-coloss analysis from the repository root.
#   bash analysis/hhla2-tmigd2-coloss/run_all.sh all       # downloads (cached), TOGA and RefSeq tables, numbers, figure
#   bash analysis/hhla2-tmigd2-coloss/run_all.sh figures   # numbers.json and the figure from the existing results/
# 01_toga.py reads 681 TOGA tables on one core (about 10 minutes, under 1 GB of memory, mostly file reading).
# Set BB_PYTHON to choose the interpreter (needs pandas, numpy, and matplotlib); TOGA_MIRROR to link a local TOGA copy.
set -euo pipefail
stage="${1:-all}"
A=analysis/hhla2-tmigd2-coloss
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_toga.py > /dev/null && $PY 02_ncbi.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py)
