#!/usr/bin/env bash
# Run the whole neurodegeneration-primate-constraint analysis from the repository root.
#   bash analysis/neurodegeneration-primate-constraint/run_all.sh all       # downloads (cached), steps 1-2 on SLURM, 3-5
#   bash analysis/neurodegeneration-primate-constraint/run_all.sh figures   # numbers.json and figures from results/
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, pyarrow, numpy, pyBigWig, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/neurodegeneration-primate-constraint
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                 # public inputs (cached)
    sbatch --wait $A/compute.sbatch       # 01_extract.py, 02_analyze.py (about 25 minutes)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/03_numbers.py
$PY -I $A/04_fig1.py
$PY -I $A/05_fig2.py
