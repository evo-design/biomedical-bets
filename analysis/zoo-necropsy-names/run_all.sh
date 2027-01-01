#!/usr/bin/env bash
# Run the whole zoo-necropsy-names analysis from the repository root.
#   bash analysis/zoo-necropsy-names/run_all.sh all       # downloads (cached), name checks, refits on SLURM, numbers, figure
#   bash analysis/zoo-necropsy-names/run_all.sh figures   # numbers.json and the figure from the existing results/
# BB_PYTHON chooses the Python interpreter (default python3; needs pandas, numpy, scipy, biopython, and matplotlib).
# 02_gbif.py queries the GBIF API once per name and caches the answers in DATA/gbif/. The compute job takes about
# 10 minutes.
set -euo pipefail
stage="${1:-all}"
A=analysis/zoo-necropsy-names
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                      # public inputs (cached)
    (cd $A && $PY 01_pairs.py > /dev/null && $PY 02_gbif.py)
    sbatch --wait $A/compute.sbatch            # 03_pgls.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null && $PY 05_fig1.py)
