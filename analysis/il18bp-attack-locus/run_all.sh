#!/usr/bin/env bash
# Run the whole il18bp-attack-locus analysis from the repository root.
#   bash analysis/il18bp-attack-locus/run_all.sh all       # downloads (cached), compute job, numbers.json, figures
#   bash analysis/il18bp-attack-locus/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps (01-06) run in one SLURM job submitted with sbatch --wait. BB_PYTHON chooses the interpreter
# (default python3; needs pandas, scipy, anndata, openpyxl, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/il18bp-attack-locus
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
"$PY" -I $A/07_numbers.py
"$PY" -I $A/08_fig1.py
"$PY" -I $A/09_fig2.py
