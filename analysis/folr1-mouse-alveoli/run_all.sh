#!/usr/bin/env bash
# Run the folr1-mouse-alveoli analysis from the repository root.
#   bash analysis/folr1-mouse-alveoli/run_all.sh all       # downloads (cached), one compute job, numbers, figure
#   bash analysis/folr1-mouse-alveoli/run_all.sh figures   # numbers.json and the figure from existing results/
# BB_PYTHON  interpreter with pandas, scipy, and matplotlib (default python3)
# CENSUS_PY  interpreter with cellxgene_census 1.18 for the Census pull, which is cached after the first run
#            (default $BB_PYTHON)
# Step 03 (03_census_pull.py) is a fetch step: it reads the CELLxGENE Census (pinned release 2025-11-08) over the
# network inside the compute job, because it needs 24 GB, and caches its tables under
# $BB_DATA/folr1-mouse-alveoli/census/ (marked by DONE), so later runs make no network calls.
# The compute job (steps 01 to 05) takes about 30 minutes with 2 CPUs and 48 GB; pigz and mawk must be on the PATH.
set -euo pipefail
MODE="${1:-all}"
A=analysis/folr1-mouse-alveoli
J="${BB_JOB_NAME:-bb_folr1-mouse-alveoli}"   # SLURM job-name prefix
export BB_PYTHON="${BB_PYTHON:-python3}"
export CENSUS_PY="${CENSUS_PY:-$BB_PYTHON}"
mkdir -p data/logs $A/results $A/figures
case "$MODE" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=${J}_compute --export=ALL $A/run_step.sbatch \
        01_gse136831.py 02_tabula_muris.py 03_census_pull.py 04_bulk.py 05_tables.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: run_all.sh [all|figures]" >&2; exit 2 ;;
esac
cd $A
"$BB_PYTHON" 06_numbers.py > /dev/null
"$BB_PYTHON" 07_fig1.py
echo "done: $A/numbers.json, $A/figures/fig1.png"
