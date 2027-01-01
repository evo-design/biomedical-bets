#!/usr/bin/env bash
# Run the whole gmip-guide-mrps33 analysis from the repository root.
#   bash analysis/gmip-guide-mrps33/run_all.sh all       # downloads (cached), every step, numbers, figures
#   bash analysis/gmip-guide-mrps33/run_all.sh figures   # numbers.json and figures from the existing results/
# Light steps (01, 04, 05, 07) run in the calling shell (each under a minute, one core, under 3 GB).
# The heavy steps (02, 03, 06) run in one SLURM job (compute.sbatch, about 20 to 25 minutes) submitted with sbatch --wait.
# BB_PYTHON   Python with pandas, numpy, scipy, pyarrow, anndata, openpyxl, pyfaidx, matplotlib (default python3)
set -euo pipefail
stage="${1:-all}"
A=analysis/gmip-guide-mrps33
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON -I"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_k562_rpe1.py
    $PY $A/04_seed_sites.py
    $PY $A/05_tables.py
    sbatch --wait --export=ALL $A/compute.sbatch
    $PY $A/07_orion_xaira_summary.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/10_numbers.py
$PY $A/11_fig1.py
$PY $A/12_fig2.py
