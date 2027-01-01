#!/usr/bin/env bash
# Run the whole adamts5-connective-tissue analysis from the repository root.
#   bash analysis/adamts5-connective-tissue/run_all.sh all       # downloads (cached), analysis steps, numbers.json, figures
#   bash analysis/adamts5-connective-tissue/run_all.sh figures   # numbers.json and figures from the existing results/
# The analysis steps run as one SLURM job (sbatch --wait). Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/adamts5-connective-tissue
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/01_05_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/06_numbers.py
$PY -I $A/07_figures.py
