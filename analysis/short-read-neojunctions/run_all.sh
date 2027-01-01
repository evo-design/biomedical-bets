#!/usr/bin/env bash
# Run the short-read-neojunctions analysis from the repository root.
#   bash analysis/short-read-neojunctions/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/short-read-neojunctions/run_all.sh figures   # numbers.json and figures from the existing results/
# Steps 01-07 run in order inside one SLURM job (step.sbatch, submitted with sbatch --wait; 4 CPUs, 16 GB), because the
# cluster caps running jobs per user. BB_LOCAL=1 runs the same script in this shell instead (about 15 CPU-minutes and
# 5 GB). Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/short-read-neojunctions
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    STEPS="01_junction_set.py 02_fetch_snaptron.py 03_tables.py 04_tcga.py 05_sra.py 06_kmer_scan.py 07_junction_loss.py"
    if [ "${BB_LOCAL:-0}" = 1 ]; then
      bash $A/step.sbatch $STEPS
    else
      sbatch --wait -J bb_short-read-neojunctions_steps $A/step.sbatch $STEPS
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 08_numbers.py)
(cd $A && $PY 09_fig1.py)
(cd $A && $PY 10_fig2.py)
