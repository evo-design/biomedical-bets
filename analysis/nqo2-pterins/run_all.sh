#!/usr/bin/env bash
# Run the whole nqo2-pterins analysis from the repository root.
#   bash analysis/nqo2-pterins/run_all.sh all       # downloads (cached), step 01, numbers, figures
#   bash analysis/nqo2-pterins/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step takes seconds to a minute once the downloads are in place, so no step goes through SLURM.
# BB_PYTHON chooses the interpreter (numpy, pandas, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/nqo2-pterins
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_analysis.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 02_numbers.py > /dev/null)
$PY $A/03_fig1.py
$PY $A/04_fig2.py
