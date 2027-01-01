#!/usr/bin/env bash
# Run the whole islet-cytokine-sstr2 analysis from the repository root.
#   bash analysis/islet-cytokine-sstr2/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/islet-cytokine-sstr2/run_all.sh figures   # numbers.json and the figure from the existing results/
# The compute steps run in one SLURM job (sbatch --wait, about 2 minutes). Set BB_PYTHON to choose the interpreter
# (default python3; needs pandas, scipy, h5py, openpyxl, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/islet-cytokine-sstr2
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
