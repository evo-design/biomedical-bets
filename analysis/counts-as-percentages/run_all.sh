#!/usr/bin/env bash
# Run the whole counts-as-percentages analysis from the repository root.
#   bash analysis/counts-as-percentages/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/counts-as-percentages/run_all.sh figures   # numbers.json and the figures from the existing results/
# The full-registry scan runs as one SLURM job (sbatch --wait, about 2 minutes); the other steps take seconds.
# Set BB_PYTHON to choose the interpreter (default python3). The readings of the sampled measures (by a large language
# model, Claude Opus 5.5) are an input (adjudication.tsv); 05_numbers.py stops if they do not match the sample drawn
# by the scan.
set -euo pipefail
stage="${1:-all}"
A=analysis/counts-as-percentages
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                          # registry pages, PRESERVE 1 record, analysis plan, paper (cached)
    (cd $A && $PY 02_record.py)                    # PRESERVE 1 record against the paper and the analysis plan
    sbatch --wait --export=ALL $A/03_scan.sbatch   # 01 --verify, 03_scan.py, 04_review_dump.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null)
(cd $A && $PY 06_fig1.py)
(cd $A && $PY 07_fig2.py)
