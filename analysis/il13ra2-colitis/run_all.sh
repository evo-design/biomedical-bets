#!/usr/bin/env bash
# Run the whole il13ra2-colitis analysis from the repository root.
#   bash analysis/il13ra2-colitis/run_all.sh all       # downloads (cached), the analysis, numbers.json, figures
#   bash analysis/il13ra2-colitis/run_all.sh figures   # numbers.json and figures from the existing results/
# The analysis reads gene-level values from six GEO series matrices and the scale of one whole matrix: about 20 s of
# CPU time and under 1 GB of memory on one core, so every step runs in the calling shell (no SLURM job).
# Scripts that read downloaded files run with -I (isolated mode). Set BB_PYTHON to choose the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/il13ra2-colitis
export BB_PYTHON="${BB_PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY -I $A/01_expression.py > data/logs/bb_il13ra2-colitis_01.log
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/02_numbers.py > /dev/null
$PY -I $A/03_fig1.py
$PY -I $A/04_fig2.py
