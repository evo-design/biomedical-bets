#!/usr/bin/env bash
# Run the lupus-neutrophil-series analysis from the repository root.
#   bash analysis/lupus-neutrophil-series/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/lupus-neutrophil-series/run_all.sh figures   # numbers.json and the figures from the existing results/
# One SLURM job (02_reads.sbatch, sbatch --wait) does the heavy steps: reads, whole-run comparison, genotyping,
# concordance, read identity, people counts and differential expression. With cached reads it took 14 minutes plus queue time (32 CPUs).
# BB_PYTHON: interpreter for the light steps and figures (default python3). The SLURM steps use an environment with
# pysam and pydeseq2 0.5.4 (BB_PYTHON_DE, default python3; see README).
set -euo pipefail
stage="${1:-all}"
A=analysis/lupus-neutrophil-series
PY="${BB_PYTHON:-python3}"
PYDE="${BB_PYTHON_DE:-python3}"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                      # GEO files and live records, ENA reports, Reactome, MANE, hg38 (cached)
    $PYDE -I $A/01_manifest.py                 # run manifest (140 runs)
    $PYDE -I $A/01_records.py                  # titles vs characteristics, duplicate counts, cross-series counts, records
    sbatch --wait $A/02_reads.sbatch           # 02_*, 03_wholerun, 04_concordance, 05_people, 06_de
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/07_numbers.py
$PY -I $A/08_fig1.py
$PY -I $A/09_fig2.py
