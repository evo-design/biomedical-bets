#!/usr/bin/env bash
# Run the whole tead-score-stroma analysis from the repository root.
#   bash analysis/tead-score-stroma/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/tead-score-stroma/run_all.sh figures   # numbers.json and figures from the existing results/
# SLURM steps are submitted with sbatch --wait. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/tead-score-stroma
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_extract.sbatch    # 01_wu_extract.py, about 2 minutes
    sbatch --wait --export=ALL $A/02_analysis.sbatch   # 02_wu_analysis.py, 03_tcga.py and 04_feline.py, about 10 minutes
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
$PY $A/07_fig2.py
