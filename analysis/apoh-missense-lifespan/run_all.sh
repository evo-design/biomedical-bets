#!/usr/bin/env bash
# Run the whole apoh-missense-lifespan analysis from the repository root.
#   bash analysis/apoh-missense-lifespan/run_all.sh all       # downloads (cached), steps 1-2 on SLURM, steps 3-6
#   bash analysis/apoh-missense-lifespan/run_all.sh figures   # numbers.json and the figure from existing results/
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, pyarrow, numpy, scipy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/apoh-missense-lifespan
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                 # public inputs (cached)
    sbatch --wait $A/compute.sbatch       # 01_ot_extract.py, 02_outcome_windows.py (about 5 minutes)
    $PY -I $A/03_harmonize.py             # allele alignment and Wald ratios
    $PY -I $A/04_tests.py                 # lifespan tests, lead against signal 2, platforms, colocalization
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/05_numbers.py
$PY -I $A/06_fig1.py
