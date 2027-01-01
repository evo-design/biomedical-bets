#!/usr/bin/env bash
# Run the whole mouse-heart-itgb6 analysis from the repository root.
#   bash analysis/mouse-heart-itgb6/run_all.sh all       # downloads (cached), compute steps, numbers.json, figures 1 and 2
#   bash analysis/mouse-heart-itgb6/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 05 run in one SLURM job (about 15 minutes, 48 GB), submitted with sbatch --wait through run_step.sbatch.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/mouse-heart-itgb6
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_mouse-heart-itgb6_compute $A/run_step.sbatch \
      01_gtex_recount3.py 02_bulk_tables.py 03_bgee_scores.py 04_ratios.py 05_hpa_cells.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py > /dev/null
$PY $A/07_fig1.py
$PY $A/08_fig2.py
