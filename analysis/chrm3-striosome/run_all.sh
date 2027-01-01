#!/usr/bin/env bash
# Run the whole chrm3-striosome analysis from the repository root.
#   bash analysis/chrm3-striosome/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/chrm3-striosome/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps run in one SLURM job (sbatch --wait). Set BB_PYTHON to choose the Python interpreter (default
# python3) and BB_RSCRIPT to an Rscript with SeuratObject installed (default Rscript).
set -euo pipefail
stage="${1:-all}"
A=analysis/chrm3-striosome
export BB_PYTHON="${BB_PYTHON:-python3}"
export BB_RSCRIPT="${BB_RSCRIPT:-Rscript}"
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
$PY $A/04_numbers.py
$PY $A/05_figures.py
