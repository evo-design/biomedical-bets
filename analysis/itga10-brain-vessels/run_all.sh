#!/usr/bin/env bash
# Run the whole itga10-brain-vessels analysis from the repository root.
#   bash analysis/itga10-brain-vessels/run_all.sh all       # downloads (cached), compute steps, numbers.json, figure 1
#   bash analysis/itga10-brain-vessels/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Step 01 (proteomes, about 3 minutes, 1 GB) runs locally; steps 02 and 03 (single-cell matrices, about 10 minutes,
# up to 48 GB) run in one SLURM job submitted with sbatch --wait through run_step.sbatch.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/itga10-brain-vessels
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_proteome.py)
    sbatch --wait --job-name="${BB_JOB_NAME:-bb_itga10-brain-vessels_compute}" --export=ALL $A/run_step.sbatch 02_sorted_ec.py 03_atlases.py \
      > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null)
(cd $A && $PY 05_fig1.py)
