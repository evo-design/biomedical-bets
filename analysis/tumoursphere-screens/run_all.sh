#!/usr/bin/env bash
# Run the whole tumoursphere-screens analysis from the repository root.
#   bash analysis/tumoursphere-screens/run_all.sh all       # downloads (cached), step 01, numbers.json, figures
#   bash analysis/tumoursphere-screens/run_all.sh figures   # numbers.json and figures from the existing results/
# Step 01 is light (one core, under 1 GB, about 3 minutes) and runs in the current shell by default; set BB_SLURM=1
# to submit it through SLURM with sbatch --wait instead. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/tumoursphere-screens
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    if [ "${BB_SLURM:-0}" = "1" ]; then
      sbatch --wait --export=ALL $A/01_compute.sbatch
    else
      $PY $A/01_compute.py > data/logs/tumoursphere-screens_01_compute.log
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/02_numbers.py
$PY $A/03_fig1.py
$PY $A/04_fig2.py
