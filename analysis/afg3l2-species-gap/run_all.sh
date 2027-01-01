#!/usr/bin/env bash
# Run the whole afg3l2-species-gap analysis from the repository root.
#   bash analysis/afg3l2-species-gap/run_all.sh all       # downloads (cached), screen scaling and genome check on SLURM, numbers, figure
#   bash analysis/afg3l2-species-gap/run_all.sh figures   # numbers.json and the figure from the existing results/
# BB_PYTHON chooses the Python interpreter (default python3; needs pandas, numpy, and matplotlib); TBLASTN, BLASTP,
# and SAMTOOLS choose the binaries (default: on PATH). The compute job takes about 5 minutes.
set -euo pipefail
stage="${1:-all}"
A=analysis/afg3l2-species-gap
export BB_PYTHON="${BB_PYTHON:-python3}"
export TBLASTN="${TBLASTN:-tblastn}" BLASTP="${BLASTP:-blastp}" SAMTOOLS="${SAMTOOLS:-samtools}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh               # public inputs (cached)
    sbatch --wait $A/compute.sbatch     # ORCS extraction, 01_screens.py, 02_locus.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_figures.py)
