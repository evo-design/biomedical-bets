#!/usr/bin/env bash
# Run the whole kyat3-hmtb analysis from the repository root.
#   bash analysis/kyat3-hmtb/run_all.sh all       # downloads (cached; SLURM), every step, numbers.json, figures
#   bash analysis/kyat3-hmtb/run_all.sh figures   # numbers.json and figures from the existing results/
# The download step is network-bound and runs through SLURM (sbatch --wait); set BB_LOCAL=1 to run it in this shell.
# Once the downloads are cached it only checks them. Every other step is light (one core, seconds).
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/kyat3-hmtb
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    if [ "${BB_LOCAL:-0}" = "1" ]; then
      bash $A/fetch_data.sh
    else
      sbatch --wait $A/01_fetch.sbatch   # fetch_data.sh: catalog records, summary-statistic rows, eQTLGen, API records
    fi
    $PY $A/03_assoc.py > /dev/null
    $PY $A/04_gene.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
$PY $A/07_fig2.py
