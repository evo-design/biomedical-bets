#!/usr/bin/env bash
# Run the whole fmo3-visceral-precursors analysis from the repository root.
#   bash analysis/fmo3-visceral-precursors/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/fmo3-visceral-precursors/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps run in one SLURM job (sbatch --wait). Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/fmo3-visceral-precursors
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
$PY $A/04_numbers.py
$PY $A/05_fig1.py
