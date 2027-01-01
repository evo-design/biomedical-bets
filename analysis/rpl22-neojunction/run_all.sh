#!/usr/bin/env bash
# Run the rpl22-neojunction analysis from the repository root.
#   bash analysis/rpl22-neojunction/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/rpl22-neojunction/run_all.sh figures   # numbers.json and figures from the existing results/
# The two heavier steps (reading the 1.1 GB SRA sample table, scanning hg38) run in one SLURM job with sbatch --wait;
# BB_LOCAL=1 runs them in this shell instead (about 4 CPU-minutes and 3 GB), for when the queue is blocked.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/rpl22-neojunction
export BB_PYTHON="${BB_PYTHON:-python3}"
export POLARS_MAX_THREADS="${POLARS_MAX_THREADS:-2}"   # the light steps run on the login node
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_fetch_snaptron.py)
    STEPS="02_tables.py 06_kmer.py"
    if [ "${BB_LOCAL:-0}" = 1 ]; then
      bash $A/step.sbatch $STEPS
    else
      sbatch --wait -J bb_rpl22-neojunction_steps $A/step.sbatch $STEPS
    fi
    (cd $A && $PY 03_gtex_tcga.py)
    (cd $A && $PY 04_sra.py)
    (cd $A && $PY 05_pooled.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 07_numbers.py)
(cd $A && $PY 08_fig1.py)
(cd $A && $PY 09_fig2.py)
