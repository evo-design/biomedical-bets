#!/usr/bin/env bash
# Run the whole il1a-rodent-liver analysis from the repository root.
#   bash analysis/il1a-rodent-liver/run_all.sh all       # downloads (cached), compute step on SLURM, numbers, figures
#   bash analysis/il1a-rodent-liver/run_all.sh figures   # numbers.json and the figures from existing results/
# The compute step (bulk and single-cell tables) runs as one SLURM job (1 core, under 2 GB of 24 GB requested,
# about 1 minute; sbatch --wait). Set LOCAL=1 to run it in the current shell instead. BB_PYTHON chooses the interpreter
# (default python3; needs pandas, numpy, scipy, h5py, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/il1a-rodent-liver
PY="${BB_PYTHON:-python3}"
export BB_PYTHON="$PY"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p "${BB_DATA:-data}/logs"
    if [ "${LOCAL:-0}" = "1" ]; then
      bash $A/compute.sbatch
    else
      sbatch --wait --export=ALL $A/compute.sbatch
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py && $PY 05_fig2.py)
