#!/usr/bin/env bash
# Run the whole slc52a1-acisoga analysis from the repository root.
#   bash analysis/slc52a1-acisoga/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/slc52a1-acisoga/run_all.sh figures   # numbers.json and figure from the existing results/
# Step 1 reads about 16 GB of Open Targets parquet, so it is sent to SLURM (sbatch --wait); set BB_LOCAL=1 to run it
# in this shell instead (4 cores and about 40 GB of memory). Every other step is light (one core, under a minute).
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/slc52a1-acisoga
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p data/logs
    if [ "${BB_LOCAL:-0}" = "1" ]; then
      $PY $A/01_ot_region.py
    else
      sbatch --wait $A/01_ot_region.sbatch
    fi
    $PY $A/02_locus.py
    $PY $A/03_hpa_genes.py
    $PY $A/04_coloc_summary.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py > /dev/null
$PY $A/06_fig1.py
