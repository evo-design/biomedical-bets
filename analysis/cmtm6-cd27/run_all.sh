#!/usr/bin/env bash
# Run the whole cmtm6-cd27 analysis from the repository root.
#   bash analysis/cmtm6-cd27/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/cmtm6-cd27/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step runs in under a minute on one core with under 1 GB of memory, so there are no SLURM steps. A first
# download of the Orru rows takes 30 to 60 minutes of paced HTTP requests; fetch.sbatch runs it on the cluster.
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, numpy, scipy, openpyxl, and matplotlib);
# the downloads also need curl, unzip, gzip, and tabix (htslib).
set -euo pipefail
stage="${1:-all}"
A=analysis/cmtm6-cd27
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_orru.py
    $PY $A/02_bloodvariome.py
    $PY $A/03_plasma.py
    $PY $A/04_bioplex.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
$PY $A/07_fig2.py
