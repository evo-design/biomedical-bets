#!/usr/bin/env bash
# Run the whole c2orf76-myeloma-clones analysis from the repository root.
#   bash analysis/c2orf76-myeloma-clones/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/c2orf76-myeloma-clones/run_all.sh figures   # numbers.json and figures from the existing results/
# The single-cell steps run through SLURM (compute.sbatch, sbatch --wait); the bulk-RNA and proteome steps are light
# and run directly. BB_PYTHON chooses the Python interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/c2orf76-myeloma-clones
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/compute.sbatch
    $PY $A/03_sorted_bulk.py
    $PY $A/04_protein.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
$PY $A/07_fig2.py
