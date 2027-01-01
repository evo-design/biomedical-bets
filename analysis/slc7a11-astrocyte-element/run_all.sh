#!/usr/bin/env bash
# Run the whole slc7a11-astrocyte-element analysis from the repository root.
#   bash analysis/slc7a11-astrocyte-element/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/slc7a11-astrocyte-element/run_all.sh figures   # numbers.json and figures from the existing results/
# 03_scan reads the whole atlas count matrix (about 167 GB) and runs through SLURM with sbatch --wait; the partition
# named in 03_scan.sbatch is specific to our cluster. The other steps are light (one core, about 1 GB) and run here.
# Set BB_PYTHON to choose the interpreter (default python3; needs numpy, pandas, scipy, matplotlib) and BB_ATLAS to
# point at the atlas (see shared/paths.py and README.md).
set -euo pipefail
stage="${1:-all}"
A=analysis/slc7a11-astrocyte-element
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_extract.py
    $PY $A/02_atlas_sources.py
    sbatch --wait $A/03_scan.sbatch
    $PY $A/04_scan_summary.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/05_numbers.py
$PY $A/06_fig1.py
$PY $A/07_fig2.py
