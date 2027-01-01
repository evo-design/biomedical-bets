#!/usr/bin/env bash
# Run the whole gc-content-axis analysis from the repository root.
#   bash analysis/gc-content-axis/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/gc-content-axis/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 04 run in one SLURM job (about 10 minutes, under 1 GB), submitted with sbatch --wait through
# run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3); it needs numpy, pandas, scipy,
# statsmodels, pyfaidx and matplotlib.
set -euo pipefail
stage="${1:-all}"
A=analysis/gc-content-axis
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_gc-content-axis_compute $A/run_step.sbatch \
      01_gene_gc.py 02_series.py 03_meta.py 04_causes.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py && $PY 07_fig2.py)
