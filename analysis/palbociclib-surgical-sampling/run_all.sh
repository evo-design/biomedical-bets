#!/usr/bin/env bash
# Run the palbociclib-surgical-sampling analysis from the repository root.
#   bash analysis/palbociclib-surgical-sampling/run_all.sh all       # downloads (cached), scores, numbers.json, figures
#   bash analysis/palbociclib-surgical-sampling/run_all.sh figures   # numbers.json and the figures from results/
# 01_scores.py takes about 2 minutes on one core and under 1 GB of memory, so it runs directly (no SLURM job).
# Set BB_PYTHON to choose the interpreter (default python3; needs numpy, scipy, pandas, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/palbociclib-surgical-sampling
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh                    # GEO series, platform annotations, MCF7 counts, gene sets (cached)
    (cd $A && $PY 01_scores.py > /dev/null)   # scores, paired changes, correlations -> results/
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 02_numbers.py > /dev/null)
(cd $A && $PY 03_figures.py)
