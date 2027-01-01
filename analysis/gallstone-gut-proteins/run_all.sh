#!/usr/bin/env bash
# Run the whole gallstone-gut-proteins analysis from the repository root.
#   bash analysis/gallstone-gut-proteins/run_all.sh all       # downloads (cached), steps 01-02, numbers.json, figures
#   bash analysis/gallstone-gut-proteins/run_all.sh figures   # numbers.json and the figures from existing results/
# Steps 01-02 are light (one core, under 200 MB; step 01 streams the 756 MB GWAS Catalog table in about 2-4 minutes,
# step 02 takes seconds), so they run in the calling shell rather than through SLURM. Set BB_PYTHON to choose the
# interpreter (default python3); it needs pandas, numpy and matplotlib, and tabix (htslib) for the downloads.
set -euo pipefail
stage="${1:-all}"
A=analysis/gallstone-gut-proteins
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs "$A/results" "$A/figures"
case "$stage" in
  all)
    bash $A/fetch_data.sh > data/logs/bb_gallstone-gut-proteins_fetch.log 2>&1 \
      || { tail -40 data/logs/bb_gallstone-gut-proteins_fetch.log >&2; exit 1; }
    ( cd $A && "$PY" 01_hubs.py && "$PY" 02_tables.py ) > data/logs/bb_gallstone-gut-proteins_steps.log 2>&1 \
      || { tail -40 data/logs/bb_gallstone-gut-proteins_steps.log >&2; exit 1; }
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
( cd $A && "$PY" 03_numbers.py > /dev/null && "$PY" 04_fig1.py && "$PY" 05_fig2.py )
