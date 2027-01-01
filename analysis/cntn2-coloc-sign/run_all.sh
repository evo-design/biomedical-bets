#!/usr/bin/env bash
# Run the whole cntn2-coloc-sign analysis from the repository root.
#   bash analysis/cntn2-coloc-sign/run_all.sh all       # downloads (cached), step 1 on SLURM, steps 2-5
#   bash analysis/cntn2-coloc-sign/run_all.sh figures   # numbers.json and the figure from existing results/
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, pyarrow, numpy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/cntn2-coloc-sign
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                 # public inputs (cached)
    sbatch --wait $A/compute.sbatch       # 01_ot_extract.py (about 15 minutes)
    $PY -I $A/02_lookups.py               # FinnGen and Pan-UK Biobank lookups at every cis CNTN2 lead
    $PY -I $A/03_tests.py                 # colocalization signs, Wald ratios, sign comparison over all FinnGen x UKB-PPP pairs
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/04_numbers.py
$PY -I $A/05_fig1.py
