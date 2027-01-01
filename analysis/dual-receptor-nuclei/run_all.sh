#!/usr/bin/env bash
# Run the whole dual-receptor-nuclei analysis from the repository root.
#   bash analysis/dual-receptor-nuclei/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/dual-receptor-nuclei/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps run in one SLURM job (sbatch --wait). Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/dual-receptor-nuclei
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
$PY $A/03_numbers.py
$PY $A/04_figures.py
