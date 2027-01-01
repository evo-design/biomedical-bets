#!/usr/bin/env bash
# Run the whole pgp-oxphos-defects analysis from the repository root.
#   bash analysis/pgp-oxphos-defects/run_all.sh all       # downloads (cached), compute steps, numbers.json, figures
#   bash analysis/pgp-oxphos-defects/run_all.sh figures   # numbers.json and figures from the existing results/
# Compute steps 01-03 and 07-08 are light (single core, under 1 GB each, about 20 minutes in total) and run in place by
# default; set BB_SLURM=1 to submit them as one SLURM job instead (sbatch --wait). Steps 07-10 make Figure 3.
# Set BB_PYTHON to choose the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/pgp-oxphos-defects
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    if [ "${BB_SLURM:-0}" = "1" ]; then
      sbatch --wait --export=ALL $A/01_compute.sbatch
    else
      $PY $A/01_hap1.py
      $PY $A/02_screens.py
      $PY $A/03_depmap.py
      $PY $A/07_pfk_hap1.py
      $PY $A/08_pfk_depmap.py
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/09_pfk_numbers.py
$PY $A/05_fig1.py
$PY $A/06_fig2.py
$PY $A/10_fig3.py
