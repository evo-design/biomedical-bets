#!/usr/bin/env bash
# Run the cd38-lung-endothelium analysis from the repository root.
#   bash analysis/cd38-lung-endothelium/run_all.sh all       # downloads (cached), one compute job, numbers, figures
#   bash analysis/cd38-lung-endothelium/run_all.sh figures   # numbers.json and the figures from existing results/
# BB_PYTHON  interpreter with pandas, scipy, and matplotlib (default python3)
# RSCRIPT    Rscript of an R installation with the Matrix package (default Rscript)
# The compute job (steps 01 to 07) takes about 15 minutes with 2 CPUs and 32 GB; pigz and mawk must be on the PATH.
set -euo pipefail
MODE="${1:-all}"
A=analysis/cd38-lung-endothelium
J=bb_cd38-lung-endothelium
export BB_PYTHON="${BB_PYTHON:-python3}"
export RSCRIPT="${RSCRIPT:-Rscript}"
mkdir -p data/logs $A/results $A/figures
case "$MODE" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=${J}_compute --export=ALL $A/run_step.sbatch \
        01_gse136831.py 02_gse135893.py 03_tabula_muris.py 04_strunz.py 05_angelidis_export.R 06_angelidis.py \
        07_tables.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: run_all.sh [all|figures]" >&2; exit 2 ;;
esac
cd $A
"$BB_PYTHON" 08_numbers.py > /dev/null
"$BB_PYTHON" 09_fig1.py
echo "done: $A/numbers.json, $A/figures/"
