#!/usr/bin/env bash
# Run the whole zfp36l1-paralog-listing analysis from the repository root.
#   bash analysis/zfp36l1-paralog-listing/run_all.sh all       # downloads (cached), compute step on SLURM, numbers, figures
#   bash analysis/zfp36l1-paralog-listing/run_all.sh figures   # numbers.json and the figures from existing results/
# The compute step (record trail, ClinVar, expression tables, GenCC scan) runs as one SLURM job (1 core, requests 6 GB,
# about 2 minutes once the inputs are downloaded; sbatch --wait). Set LOCAL=1 to run it in the current shell instead.
# BB_PYTHON chooses the interpreter (default python3; needs pandas, numpy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/zfp36l1-paralog-listing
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
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py && $PY 07_fig2.py)
