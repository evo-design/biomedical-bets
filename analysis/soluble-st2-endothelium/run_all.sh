#!/usr/bin/env bash
# Run the whole soluble-st2-endothelium analysis from the repository root.
#   bash analysis/soluble-st2-endothelium/run_all.sh all       # downloads (cached), compute steps, numbers.json, figures
#   bash analysis/soluble-st2-endothelium/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 04 run in one SLURM job (about 5 minutes, 16 GB), submitted with sbatch --wait through run_step.sbatch.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/soluble-st2-endothelium
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_soluble-st2-endothelium_compute $A/run_step.sbatch \
      01_gtex_isoforms.py 02_gtex_hardy.py 03_bulk_species.py 04_single_cell.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
$PY $A/07_fig2.py
