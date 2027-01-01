#!/usr/bin/env bash
# Run the whole safe-antigen-calibration analysis from the repository root.
#   bash analysis/safe-antigen-calibration/run_all.sh all       # downloads (cached), compute job, numbers, figures
#   bash analysis/safe-antigen-calibration/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute step is submitted with sbatch --wait. BB_PYTHON chooses the Python interpreter (default python3).
# 00_provenance.py is a one-off provenance step that wrote cellxgene_datasets.tsv and census_tissue_general.tsv.
set -euo pipefail
stage="${1:-all}"
A=analysis/safe-antigen-calibration
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
$PY $A/07_fig2.py
