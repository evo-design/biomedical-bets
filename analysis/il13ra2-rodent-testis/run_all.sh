#!/usr/bin/env bash
# Run the whole il13ra2-rodent-testis analysis from the repository root.
#   bash analysis/il13ra2-rodent-testis/run_all.sh all       # downloads (cached), step 01, numbers.json, figures 1 and 2
#   bash analysis/il13ra2-rodent-testis/run_all.sh figures   # numbers.json and both figures from the existing results/
# Step 01 runs as one SLURM job (about 2 minutes, 16 GB), submitted with sbatch --wait through run_step.sbatch.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/il13ra2-rodent-testis
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name="${BB_JOB_NAME:-bb_il13ra2-rodent-testis_compute}" $A/run_step.sbatch 01_bulk.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/02_numbers.py > /dev/null
$PY $A/03_fig1.py
$PY $A/04_fig2.py
