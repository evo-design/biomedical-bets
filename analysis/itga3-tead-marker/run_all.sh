#!/usr/bin/env bash
# Run the whole itga3-tead-marker analysis from the repository root.
#   bash analysis/itga3-tead-marker/run_all.sh all       # downloads (cached), steps 01-02, numbers, figures
#   bash analysis/itga3-tead-marker/run_all.sh figures   # numbers.json and figures from the existing results/
# Steps 01 and 02 are light (one core, under 1.5 GB of memory, about 25 minutes together on a shared node) and run directly; set
# BB_SLURM=1 to run them as one SLURM job instead (sbatch --wait). Set BB_PYTHON to choose the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/itga3-tead-marker
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    if [ "${BB_SLURM:-0}" = "1" ]; then
      sbatch --wait --export=ALL $A/01_compute.sbatch
    else
      $PY $A/01_extract.py
      $PY $A/02_analysis.py
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py
$PY $A/04_fig1.py
$PY $A/05_fig2.py
