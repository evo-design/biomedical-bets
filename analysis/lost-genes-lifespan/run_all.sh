#!/usr/bin/env bash
# Run the whole lost-genes-lifespan analysis from the repository root.
#   bash analysis/lost-genes-lifespan/run_all.sh all       # downloads (cached), steps 01-03 through SLURM, step 04, numbers, figure
#   bash analysis/lost-genes-lifespan/run_all.sh figures   # numbers.json and the figure from the existing results/
# The SLURM step is submitted with sbatch --wait. Step 04 reads the NCBI responses of December 27 and 28, 2026 that
# fetch_data.sh unpacks from ncbi_responses_20261227.tar.xz and ncbi_responses_20261228.tar.xz (no network call).
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/lost-genes-lifespan
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_compute.sbatch
    $PY $A/04_refseq_check.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
