#!/usr/bin/env bash
# Run the whole cd80-myeloid-3p21 analysis from the repository root.
#   bash analysis/cd80-myeloid-3p21/run_all.sh all       # downloads (cached), every step, numbers.json, figure
#   bash analysis/cd80-myeloid-3p21/run_all.sh figures   # numbers.json and figure from the existing results/
# Every step runs in under a minute on one core with under 2 GB of memory, so there are no SLURM steps. A first
# download takes 30 to 60 minutes for the 103 Orru files (fetch.sbatch) and longer for the Open Targets tables (ot.sbatch).
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, numpy, scipy, openpyxl, requests, pysam,
# pyarrow, and matplotlib); the downloads also need curl and gzip.
set -euo pipefail
stage="${1:-all}"
A=analysis/cd80-myeloid-3p21
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_orru.py
    $PY $A/02_other.py
    $PY $A/03_ot.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/05_fig1.py
