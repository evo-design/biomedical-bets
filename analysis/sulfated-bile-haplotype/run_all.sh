#!/usr/bin/env bash
# Run the whole sulfated-bile-haplotype analysis from the repository root.
#   bash analysis/sulfated-bile-haplotype/run_all.sh all       # downloads (cached), step 02, numbers.json, figures
#   bash analysis/sulfated-bile-haplotype/run_all.sh figures   # numbers.json and the figures from existing results/
# Every step is light (one core, under 200 MB, seconds once the downloads are cached), so all run in the calling
# shell rather than through SLURM. Set BB_PYTHON to choose the interpreter (default python3); it needs pandas, scipy
# and matplotlib, and tabix (htslib) for the downloads.
set -euo pipefail
stage="${1:-all}"
A=analysis/sulfated-bile-haplotype
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs "$A/results" "$A/figures"
case "$stage" in
  all)
    bash $A/fetch_data.sh > data/logs/bb_sulfated-bile-haplotype_fetch.log 2>&1 \
      || { tail -40 data/logs/bb_sulfated-bile-haplotype_fetch.log >&2; exit 1; }
    ( cd $A && "$PY" 02_tables.py ) > data/logs/bb_sulfated-bile-haplotype_steps.log 2>&1 \
      || { tail -40 data/logs/bb_sulfated-bile-haplotype_steps.log >&2; exit 1; }
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
( cd $A && "$PY" 03_numbers.py > /dev/null && "$PY" 04_fig1.py && "$PY" 05_fig2.py )
