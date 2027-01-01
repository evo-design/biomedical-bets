#!/usr/bin/env bash
# Run the whole tspan14-type1-proteins analysis from the repository root.
#   bash analysis/tspan14-type1-proteins/run_all.sh all       # downloads (cached), steps 01-03, numbers.json, figures
#   bash analysis/tspan14-type1-proteins/run_all.sh figures   # numbers.json and the figures from existing results/
# Steps 01-02 (GWAS Catalog stream and hotspot scan, Open Targets scan; about 10 GB of memory, 20 minutes) run through SLURM;
# step 03 (lookups at the locus variants, seconds) runs in the calling shell. Set BB_PYTHON to choose the interpreter (default
# python3); it needs pandas, numpy, scipy, pyarrow, and matplotlib, and tabix (htslib) for the downloads.
set -euo pipefail
stage="${1:-all}"
A=analysis/tspan14-type1-proteins
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs "$A/results" "$A/figures" site/assets/figures/tspan14-type1-proteins
case "$stage" in
  all)
    bash $A/fetch_data.sh > data/logs/bb_tspan14-type1-proteins_fetch.log 2>&1 \
      || { tail -40 data/logs/bb_tspan14-type1-proteins_fetch.log >&2; exit 1; }
    sbatch --wait --export=ALL $A/run_steps.sbatch > /dev/null    # steps 01-02
    ( cd $A && "$PY" 03_lookups.py ) > data/logs/bb_tspan14-type1-proteins_step03.log 2>&1 \
      || { tail -40 data/logs/bb_tspan14-type1-proteins_step03.log >&2; exit 1; }
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
( cd $A && "$PY" 04_numbers.py > /dev/null && "$PY" 05_fig1.py && "$PY" 06_fig2.py )
