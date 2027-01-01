#!/usr/bin/env bash
# Run the whole rhineland-pi-loci analysis from the repository root.
#   bash analysis/rhineland-pi-loci/run_all.sh all       # downloads (cached), steps 1-4 on SLURM, numbers.json, figures
#   bash analysis/rhineland-pi-loci/run_all.sh figures   # numbers.json and the figures from the existing results/
# Steps 1-4 (steps.sbatch: Open Targets and GWAS Catalog extraction, variant sets, summary-statistic reads, tests)
# take about 10 minutes and under 64 GB of memory; elsewhere run
#   (cd analysis/rhineland-pi-loci && for s in 01_ot_extract 02_sets 03_ebi_reads 04_analyze; do python3 $s.py; done)
# BB_PYTHON chooses the Python interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/rhineland-pi-loci
PY="${BB_PYTHON:-python3}"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/steps.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py && $PY 07_fig2.py)
