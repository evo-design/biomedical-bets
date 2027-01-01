#!/usr/bin/env bash
# Run the whole plekhh3-pten analysis from the repository root.
#   bash analysis/plekhh3-pten/run_all.sh all       # downloads (cached), step 01 through SLURM, numbers.json, figures
#   bash analysis/plekhh3-pten/run_all.sh figures   # numbers.json and figures from the existing results/
# Steps 01 and 01b are submitted together with sbatch --wait (about fifteen minutes, under 24 GB). Without SLURM, run
# them directly:
#   (cd analysis/plekhh3-pten && python3 01_compute.py && python3 01b_pten_context.py)
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/plekhh3-pten
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/02_numbers.py
$PY $A/03_fig1.py
$PY $A/04_fig2.py
$PY $A/05_fig3.py
