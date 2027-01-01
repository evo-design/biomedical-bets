#!/usr/bin/env bash
# Run the whole alk7-adipocyte-address analysis from the repository root.
#   bash analysis/alk7-adipocyte-address/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/alk7-adipocyte-address/run_all.sh figures   # numbers.json and figures from the existing results/
# The extraction step (01) is submitted to SLURM with sbatch --wait (about 3 minutes, 10 GB); the other steps are
# light and run in the calling shell. BB_PYTHON chooses the Python interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/alk7-adipocyte-address
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_extract.sbatch
    $PY $A/02_surface.py
    $PY $A/03_rank.py
    $PY $A/04_protein.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
$PY $A/07_fig2.py
