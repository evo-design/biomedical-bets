#!/usr/bin/env bash
# Run the whole btnl9-cultured-brain-endothelium analysis from the repository root.
#   bash analysis/btnl9-cultured-brain-endothelium/run_all.sh all       # downloads (cached), compute steps, numbers, figure
#   bash analysis/btnl9-cultured-brain-endothelium/run_all.sh figures   # numbers.json and the figure from existing results/
# Steps 01 to 03 run in one SLURM job (about 2 minutes, under 4 GB), submitted with sbatch --wait through
# run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/btnl9-cultured-brain-endothelium
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_btnl9-cultured-brain-endothelium_compute $A/run_step.sbatch \
      01_proteome_lcm.py 02_fresh_vs_cultured.py 03_sorted_ec.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py > /dev/null
$PY $A/05_fig1.py
