#!/usr/bin/env bash
# Run the whole arhgap36-fetal-muscle analysis from the repository root.
#   bash analysis/arhgap36-fetal-muscle/run_all.sh all       # downloads (cached), steps 01-05 (one SLURM job), numbers, figures
#   bash analysis/arhgap36-fetal-muscle/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 05 run in one SLURM job (run_compute.sbatch, about 2 minutes, 1 core, under 8 GB) submitted with
# sbatch --wait; set LOCAL_RUN=1 to run them in this shell instead. Set BB_PYTHON to choose the interpreter.
set -euo pipefail
stage="${1:-all}"
A=analysis/arhgap36-fetal-muscle
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    if [ "${LOCAL_RUN:-0}" = "1" ]; then
      (cd $A && $PY 01_gtex_extract.py && $PY 02_gtex_models.py && $PY 03_cohorts.py && $PY 04_mouse.py && $PY 05_fetal.py)
    else
      sbatch --wait --export=ALL $A/run_compute.sbatch > /dev/null
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 06_numbers.py > /dev/null && $PY 07_fig1.py && $PY 08_fig2.py)
