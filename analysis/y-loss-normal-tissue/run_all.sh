#!/usr/bin/env bash
# Run the whole y-loss-normal-tissue analysis from the repository root.
#   bash analysis/y-loss-normal-tissue/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/y-loss-normal-tissue/run_all.sh figures   # numbers.json and figures from the existing results/
# The extraction step is submitted to SLURM with sbatch --wait. Set BB_PYTHON to choose the interpreter
# (default python3). Set CELLXGENE_CACHE to a local mirror of the CELLxGENE Census h5ad files to avoid downloads.
set -euo pipefail
stage="${1:-all}"
A=analysis/y-loss-normal-tissue
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_extract.sbatch
    $PY $A/02_oesophagus.py
    $PY $A/03_tissues.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/05_fig1.py
$PY $A/06_fig2.py
