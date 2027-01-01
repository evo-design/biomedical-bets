#!/usr/bin/env bash
# Run the whole pter-cortex-antisense analysis from the repository root.
#   bash analysis/pter-cortex-antisense/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/pter-cortex-antisense/run_all.sh figures   # numbers.json and figures from the existing results/
# The SLURM step (downloads, recount3, SEA-AD) is submitted with sbatch --wait; the other steps take seconds each.
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, scipy, pysam, h5py, anndata, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/pter-cortex-antisense
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    sbatch --wait $A/01_heavy.sbatch     # fetch_data.sh, 05_recount3.py, 07_seaad.py
    $PY $A/02_longreads.py
    $PY $A/03_encode_shares.py
    $PY $A/04_gtex_exons.py
    $PY $A/06_tenx.py
    $PY $A/08_protein.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/09_numbers.py
$PY $A/10_fig1.py
$PY $A/11_fig2.py
