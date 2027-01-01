#!/usr/bin/env bash
# Run the whole antithrombin-basel analysis from the repository root.
#   bash analysis/antithrombin-basel/run_all.sh all       # downloads (cached), step 1, numbers.json, figure
#   bash analysis/antithrombin-basel/run_all.sh figures   # numbers.json and figure from the existing results/
# Every step reads a few small row extracts and runs in seconds on one core, so there are no SLURM steps. Set
# BB_PYTHON to choose the interpreter (default python3; needs numpy, pandas, scipy, matplotlib) and BB_TABIX for the
# tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
A=analysis/antithrombin-basel
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_lookups.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/02_numbers.py > /dev/null
$PY $A/03_fig1.py
