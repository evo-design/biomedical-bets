#!/usr/bin/env bash
# Run the whole compara-mouse-gaps analysis from the repository root.
#   bash analysis/compara-mouse-gaps/run_all.sh all       # downloads (cached), steps 01-06 on SLURM, numbers, figure
#   bash analysis/compara-mouse-gaps/run_all.sh figures   # numbers.json and the figure from the existing results/
# BB_PYTHON chooses the Python interpreter (default python3; needs pandas, numpy, scipy, biopython, requests, and
# matplotlib); MMSEQS chooses the MMseqs2 binary (default: on PATH).
set -euo pipefail
stage="${1:-all}"
A=analysis/compara-mouse-gaps
export BB_PYTHON="${BB_PYTHON:-python3}" MMSEQS="${MMSEQS:-mmseqs}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh               # public inputs (cached)
    sbatch --wait $A/compute.sbatch     # 01-06
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 07_numbers.py > /dev/null && $PY 08_figures.py)
