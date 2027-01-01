#!/usr/bin/env bash
# Run the whole pelo-focad-msi analysis from the repository root.
#   bash analysis/pelo-focad-msi/run_all.sh all       # downloads (cached), steps 01-03 through SLURM, numbers, figures
#   bash analysis/pelo-focad-msi/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps (extraction from the large public matrices and the two analyses) run as one SLURM job with
# sbatch --wait. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/pelo-focad-msi
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_compute.sbatch all
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/05_fig1.py
$PY $A/06_fig2.py
