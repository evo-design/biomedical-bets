#!/usr/bin/env bash
# Run the whole somascan-legacy-names analysis from the repository root.
#   bash analysis/somascan-legacy-names/run_all.sh all       # downloads (cached), steps 1-5 on SLURM, numbers, figures
#   bash analysis/somascan-legacy-names/run_all.sh figures   # numbers.json and the figures from the existing results/
# Set BB_PYTHON to choose the interpreter (default python3). Downloads are cached under DATA/somascan-legacy-names/dl.
set -euo pipefail
stage="${1:-all}"
A=analysis/somascan-legacy-names
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh              # public inputs (cached)
    sbatch --wait $A/compute.sbatch    # steps 1-5 (01_extract.py ... 05_documents.py), about 1 minute on a compute node
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/06_numbers.py
$PY -I $A/07_fig1.py
$PY -I $A/08_fig2.py
