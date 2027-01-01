#!/usr/bin/env bash
# Run the replaceable-lineages analysis from the repository root.
#   bash analysis/replaceable-lineages/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/replaceable-lineages/run_all.sh figures   # numbers.json and the figures from the existing results/
# Steps 02 to 06 run in one SLURM job (about 10 minutes), submitted with sbatch --wait through run_step.sbatch. Set
# BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/replaceable-lineages
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_acs.py)                       # ACS Table 1 deaths and the lineage ceiling (seconds)
    sbatch --wait --job-name="${SBATCH_JOB_NAME:-bb_replaceable-lineages_compute}" $A/run_step.sbatch \
      02_surface.py 03_tcga_extract.py 04_census.py 05_diagnostics.py 06_scenarios.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 07_numbers.py > /dev/null)
(cd $A && $PY 08_fig1.py)
(cd $A && $PY 09_fig2.py)
