#!/usr/bin/env bash
# Run the whole ipf-nk-capillary analysis from the repository root.
#   bash analysis/ipf-nk-capillary/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/ipf-nk-capillary/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 03 run in one SLURM job (about 5 minutes, under 1 GB), submitted with sbatch --wait through
# run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3); it needs numpy, pandas, scipy,
# statsmodels and matplotlib.
set -euo pipefail
stage="${1:-all}"
A=analysis/ipf-nk-capillary
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name="${BB_JOB_NAME:-bb_ipf-nk-capillary_compute}" $A/run_step.sbatch \
      01_score.py 02_tests.py 03_singlecell.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
$PY $A/07_fig2.py
