#!/usr/bin/env bash
# Run the whole ctsh-coronary-locus analysis from the repository root.
#   bash analysis/ctsh-coronary-locus/run_all.sh all       # downloads (cached), step 1 on SLURM, steps 2-5
#   bash analysis/ctsh-coronary-locus/run_all.sh figures   # numbers.json and the figure from existing results/
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, pyarrow, numpy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/ctsh-coronary-locus
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                 # public inputs (cached)
    sbatch --wait $A/compute.sbatch       # 01_ot_extract.py (about 10 minutes)
    $PY -I $A/02_lookups.py               # outcome, SomaScan, and 1000 Genomes lookups at every cis CTSH pQTL lead
    $PY -I $A/03_tests.py                 # Wald ratios, dose-response test, allelic series, platforms, colocalization
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/04_numbers.py
$PY -I $A/05_fig1.py
