#!/usr/bin/env bash
# Run the whole fly-atlas-age-runs analysis from the repository root.
#   bash analysis/fly-atlas-age-runs/run_all.sh all       # downloads (cached), design table, SLURM compute step, numbers, figure
#   bash analysis/fly-atlas-age-runs/run_all.sh figures   # numbers.json and the figure from existing results/
# The compute step (decompress the two h5ad files, pseudobulk, age models; about 1 minute, 9 GB) runs through SLURM.
# Set BB_PYTHON to choose the interpreter (default python3; needs anndata, scipy, pandas, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/fly-atlas-age-runs
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "${BB_DATA:-data}/logs" data/logs                # compute.sbatch writes its log to data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                              # GEO GSE218661 series matrix and h5ad files (cached)
    $PY -I $A/01_design.py                             # libraries, sexes, ages, and sequencing runs from GEO
    sbatch --wait --export=ALL $A/compute.sbatch       # 02_pseudobulk.py and 03_models.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/04_numbers.py
$PY -I $A/05_fig1.py
