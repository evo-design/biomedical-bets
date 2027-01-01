#!/usr/bin/env bash
# Run the whole pcyox1-plasma-fad analysis from the repository root.
#   bash analysis/pcyox1-plasma-fad/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/pcyox1-plasma-fad/run_all.sh figures   # numbers.json and figure from the existing results/
# Step 1 reads about 16 GB of Open Targets parquet, so it is sent to SLURM (sbatch --wait); set BB_LOCAL=1 to run it
# in this shell instead (4 cores and about 40 GB of memory). Steps 2-5 are light (one core, under 2 GB; step 2 reads
# the 400 MB CLSA file in about five minutes). Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/pcyox1-plasma-fad
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p data/logs
    if [ "${BB_LOCAL:-0}" = "1" ]; then
      $PY $A/01_ot.py
    else
      sbatch --wait $A/01_ot.sbatch
    fi
    $PY $A/02_clsa.py
    $PY $A/03_catalog.py
    $PY $A/04_instruments.py
    $PY $A/05_context.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py > /dev/null
$PY $A/07_fig1.py
