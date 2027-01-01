#!/usr/bin/env bash
# Run the whole cpz-sod3-tail analysis from the repository root.
#   bash analysis/cpz-sod3-tail/run_all.sh all       # downloads (cached), steps 01-03, numbers.json, figures
#   bash analysis/cpz-sod3-tail/run_all.sh figures   # numbers.json and the figures from existing results/
# Steps 01-02 (GWAS Catalog stream and Open Targets scan; about 10 GB of memory, a few minutes) run through SLURM;
# step 03 (region tables, seconds) runs in the calling shell. Set BB_PYTHON to choose the interpreter (default
# python3); it needs pandas, numpy, scipy, pyarrow, and matplotlib, and tabix (htslib) for the downloads.
set -euo pipefail
stage="${1:-all}"
A=analysis/cpz-sod3-tail
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs "$A/results" "$A/figures" site/assets/figures/cpz-sod3-tail
case "$stage" in
  all)
    bash $A/fetch_data.sh > data/logs/bb_cpz-sod3-tail_fetch.log 2>&1 \
      || { tail -40 data/logs/bb_cpz-sod3-tail_fetch.log >&2; exit 1; }
    sbatch --wait --export=ALL $A/run_steps.sbatch > /dev/null    # steps 01-02
    ( cd $A && "$PY" 03_locus.py ) > data/logs/bb_cpz-sod3-tail_step03.log 2>&1 \
      || { tail -40 data/logs/bb_cpz-sod3-tail_step03.log >&2; exit 1; }
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
( cd $A && "$PY" 04_numbers.py > /dev/null && "$PY" 05_fig1.py && "$PY" 06_fig2.py )
