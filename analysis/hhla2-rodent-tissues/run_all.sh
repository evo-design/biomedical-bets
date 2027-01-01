#!/usr/bin/env bash
# Run the whole hhla2-rodent-tissues analysis from the repository root.
#   bash analysis/hhla2-rodent-tissues/run_all.sh all       # downloads and alignments (cached), tables, numbers, figures
#   bash analysis/hhla2-rodent-tissues/run_all.sh figures   # numbers.json and the figures from the existing results/
# fetch_data.sh submits align.sbatch (SLURM, sbatch --wait, about 1 hour on 32 cores) when the guinea-pig alignments
# are missing; the analysis steps run on one core in a few minutes. Set BB_PYTHON to a Python with pandas, numpy,
# matplotlib, and xlrd.
set -euo pipefail
stage="${1:-all}"
A=analysis/hhla2-rodent-tissues
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_bens.py > /dev/null && $PY 02_lu.py > /dev/null && $PY 03_gp_counts.py > /dev/null)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null && $PY 05_fig1.py && $PY 06_fig2.py)
