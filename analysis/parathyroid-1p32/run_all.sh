#!/usr/bin/env bash
# Run the whole parathyroid-1p32 analysis from the repository root.
#   bash analysis/parathyroid-1p32/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/parathyroid-1p32/run_all.sh figures   # numbers.json and figures from the existing results/
# The genome-wide scan (01) runs through SLURM with sbatch --wait (about 2 minutes, 1 core, 3.5 GB peak of a 12 GB request); the other steps
# take seconds to a minute on one core. Set BB_PYTHON to choose the interpreter (default python3; needs numpy, pandas,
# scipy and matplotlib); tabix must be on PATH.
set -euo pipefail
stage="${1:-all}"
A=analysis/parathyroid-1p32
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_scan.sbatch
    $PY $A/02_lookups.py
    $PY $A/03_locus.py
    $PY $A/04_pth_leads.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_numbers.py
$PY $A/09_fig1.py
$PY $A/10_fig2.py
