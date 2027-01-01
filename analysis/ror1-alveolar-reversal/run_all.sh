#!/usr/bin/env bash
# Run the ror1-alveolar-reversal analysis from the repository root.
#   bash analysis/ror1-alveolar-reversal/run_all.sh all       # downloads (cached), one compute job, numbers, figure
#   bash analysis/ror1-alveolar-reversal/run_all.sh figures   # numbers.json and the figure from existing results/
# BB_PYTHON  interpreter with pandas, scipy, and matplotlib (default python3)
# CENSUS_PY  interpreter with cellxgene_census 1.18 for the Census pull, which is cached after the first run
#            (default $BB_PYTHON)
# BB_JOB_NAME  SLURM job name of the compute job (default bb_ror1-alveolar-reversal_compute)
# The compute job (steps 01 to 04) takes about 70 minutes with 2 CPUs and 48 GB on the first run (Census pull) and a few
# minutes once the pull is cached; pigz and mawk must be on the PATH.
set -euo pipefail
MODE="${1:-all}"
A=analysis/ror1-alveolar-reversal
J=bb_ror1-alveolar-reversal
export BB_PYTHON="${BB_PYTHON:-python3}"
export CENSUS_PY="${CENSUS_PY:-$BB_PYTHON}"
mkdir -p data/logs $A/results $A/figures
case "$MODE" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=${BB_JOB_NAME:-${J}_compute} --export=ALL $A/run_step.sbatch \
        01_gse136831.py 02_gse148487.py 03_census_pull.py 04_tables.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: run_all.sh [all|figures]" >&2; exit 2 ;;
esac
cd $A
"$BB_PYTHON" 05_numbers.py > /dev/null
"$BB_PYTHON" 06_fig1.py
echo "done: $A/numbers.json, $A/figures/fig1.png"
