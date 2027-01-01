#!/usr/bin/env bash
# Run the whole znf675-carnosinase analysis from the repository root.
#   bash analysis/znf675-carnosinase/run_all.sh all       # downloads (cached), steps 1-2 on SLURM, steps 3-7
#   bash analysis/znf675-carnosinase/run_all.sh figures   # numbers.json and the figures from existing results/
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, pyarrow, numpy, scipy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/znf675-carnosinase
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                 # public inputs (cached)
    sbatch --wait $A/compute.sbatch       # 01_ot_extract.py, 02_kzfp_chipexo.py (about 5 minutes)
    $PY -I $A/03_ratio.py                 # allele look-ups and the CNDP1-mediated ratio test
    $PY -I $A/04_gtex_species.py          # GTEx v8 eQTL statistics and mouse orthologs
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/05_numbers.py
$PY -I $A/06_fig1.py
$PY -I $A/07_fig2.py
