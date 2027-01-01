#!/usr/bin/env bash
# Run the whole dcr3-lifespan analysis from the repository root.
#   bash analysis/dcr3-lifespan/run_all.sh all       # downloads (cached), steps 01-04 through SLURM, step 05, numbers, figure
#   bash analysis/dcr3-lifespan/run_all.sh figures   # numbers.json and the figure from the existing results/
# The SLURM step is submitted with sbatch --wait. Step 05 reads the NCBI responses downloaded by fetch_data.sh.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/dcr3-lifespan
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL --job-name="${BB_JOB_NAME:-bb_dcr3-lifespan_compute}" $A/01_compute.sbatch
    $PY $A/05_refseq.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py
$PY $A/07_fig1.py
