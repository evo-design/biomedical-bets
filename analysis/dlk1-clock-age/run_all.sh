#!/usr/bin/env bash
# Run the whole dlk1-clock-age analysis from the repository root.
#   bash analysis/dlk1-clock-age/run_all.sh all       # downloads (cached), steps 1-4, numbers.json, figure
#   bash analysis/dlk1-clock-age/run_all.sh figures   # numbers.json and the figure from the existing results/
# Steps 1-2 scan the Open Targets credible_set_variant and colocalisation tables (about 16 GB together) and the Timmers
# parental-lifespan file through SLURM (sbatch --wait; a few minutes on 2 cores, 32 GB). Steps 3-6 run in under a
# minute on one core. Set BB_PYTHON to choose the interpreter (default python3; needs pandas, pyarrow, numpy, scipy,
# openpyxl, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/dlk1-clock-age
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_extract.sbatch
    $PY $A/03_clock_tally.py
    $PY $A/04_dlk1.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
