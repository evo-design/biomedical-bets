#!/usr/bin/env bash
# Run the whole anti-il1a-olink analysis from the repository root.
#   bash analysis/anti-il1a-olink/run_all.sh all       # downloads (cached), compute job, numbers.json, figure
#   bash analysis/anti-il1a-olink/run_all.sh figures   # numbers.json and the figure from the existing results/
# Steps 01 and 02 run in one SLURM job submitted with sbatch --wait. BB_PYTHON chooses the interpreter (default
# python3; needs numpy, pandas, scipy and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/anti-il1a-olink
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/compute.sbatch > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
"$PY" -I $A/03_numbers.py
"$PY" -I $A/04_fig1.py
