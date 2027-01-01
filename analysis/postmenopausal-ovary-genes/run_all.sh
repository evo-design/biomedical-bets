#!/usr/bin/env bash
# Run the whole postmenopausal-ovary-genes analysis from the repository root.
#   bash analysis/postmenopausal-ovary-genes/run_all.sh all       # downloads (cached), extraction, models, numbers, figure
#   bash analysis/postmenopausal-ovary-genes/run_all.sh figures   # numbers.json and the figure from existing results/
# Step 1 reads the 1.6 GB GTEx TPM table and runs through SLURM (sbatch --wait; 2 cores, 16 GB, about 2 minutes).
# The other steps are light (one core, about two minutes including 10,000 permutations, under 2 GB). BB_PYTHON chooses the Python interpreter
# (default python3; needs pandas, numpy, scipy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/postmenopausal-ovary-genes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p data/logs                          # 01_extract.sbatch writes its log to data/logs/
    sbatch --wait $A/01_extract.sbatch          # ovary columns of the GTEx v8 TPM table
    (cd $A && $PY 02_models.py > /dev/null)     # per-gene age models in each age group; selection test
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py > /dev/null && $PY 04_fig1.py)
