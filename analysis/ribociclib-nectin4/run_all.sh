#!/usr/bin/env bash
# Run the whole ribociclib-nectin4 analysis from the repository root.
#   bash analysis/ribociclib-nectin4/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/ribociclib-nectin4/run_all.sh figures   # numbers.json and figures from the existing results/
# SLURM steps are submitted with sbatch --wait. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/ribociclib-nectin4
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_pseudobulk.sbatch     # about 5 minutes
    sbatch --wait $A/02_analysis.sbatch       # 02_feline.py and 03_bulk_cohorts.py, about 1 minute
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/05_fig1.py
$PY $A/06_fig2.py
