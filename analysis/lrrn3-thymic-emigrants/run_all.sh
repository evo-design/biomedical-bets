#!/usr/bin/env bash
# Run the whole lrrn3-thymic-emigrants analysis from the repository root.
#   bash analysis/lrrn3-thymic-emigrants/run_all.sh all       # downloads (cached), SLURM compute, numbers, figures
#   bash analysis/lrrn3-thymic-emigrants/run_all.sh figures   # numbers.json and figures from the existing results/
# The heavy steps (01_cohorts.py for OneK1K and AIDA, 02_hao.py, 03_gse157007.py) run in one SLURM job
# (sbatch --wait); 04_gse72400.py is light. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/lrrn3-thymic-emigrants
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/compute.sbatch
    $PY $A/04_gse72400.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_figures.py
