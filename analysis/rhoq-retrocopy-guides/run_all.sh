#!/usr/bin/env bash
# Run the whole rhoq-retrocopy-guides analysis from the repository root.
#   bash analysis/rhoq-retrocopy-guides/run_all.sh all       # downloads (cached), compute step on SLURM, numbers, figures
#   bash analysis/rhoq-retrocopy-guides/run_all.sh figures   # numbers.json and the figures from existing results/
# The compute step runs as one SLURM job (compute.sbatch; 8 cores, 40 GB, about 40 minutes; sbatch --wait). Set LOCAL=1
# to run it in the current shell instead. BB_PYTHON chooses the interpreter (pandas, scipy, matplotlib, pyfaidx);
# MINIMAP2 the minimap2 binary.
set -euo pipefail
stage="${1:-all}"
A=analysis/rhoq-retrocopy-guides
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p "${BB_DATA:-data}/logs"
    rm -rf $A/results
    if [ "${LOCAL:-0}" = "1" ]; then
      bash $A/compute.sbatch
    else
      sbatch --wait --export=ALL $A/compute.sbatch
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/05_fig1.py
$PY $A/06_fig2.py
