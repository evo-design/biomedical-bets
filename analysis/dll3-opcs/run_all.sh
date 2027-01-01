#!/usr/bin/env bash
# Run the whole dll3-opcs analysis from the repository root.
#   bash analysis/dll3-opcs/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/dll3-opcs/run_all.sh figures   # numbers.json and figures from the existing results/
# SLURM steps are submitted with sbatch --wait. BB_PYTHON chooses the Python interpreter (default python3) and
# BB_RSCRIPT the Rscript used for the Garcia 2022 counts (default Rscript; needs the Matrix package).
# 00_scan_obs.py and 00_select_datasets.py are a one-off provenance step that wrote cellxgene_datasets.tsv; see README.
set -euo pipefail
stage="${1:-all}"
A=analysis/dll3-opcs
export BB_PYTHON="${BB_PYTHON:-python3}"
export BB_RSCRIPT="${BB_RSCRIPT:-Rscript}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    # the two compute jobs are independent; run them side by side and wait for both
    sbatch --wait $A/01_cxg_extract.sbatch & p1=$!
    sbatch --wait $A/03_outside.sbatch & p2=$!
    wait $p1
    wait $p2
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
$PY $A/07_fig2.py
