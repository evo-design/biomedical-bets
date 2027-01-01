#!/usr/bin/env bash
# Run the whole c3orf85-hdl analysis from the repository root.
#   bash analysis/c3orf85-hdl/run_all.sh all       # downloads (cached), steps 1-2 on SLURM, numbers.json, figure
#   bash analysis/c3orf85-hdl/run_all.sh figures   # numbers.json and figure from the existing results/
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, pyarrow, numpy and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/c3orf85-hdl
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/compute.sbatch   # 01_ot_locus.py, 02_hpa_cells.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py
$PY $A/04_fig1.py
