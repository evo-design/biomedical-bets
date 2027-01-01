#!/usr/bin/env bash
# Run the whole ileum-colon-swaps analysis from the repository root.
#   bash analysis/ileum-colon-swaps/run_all.sh all       # downloads (cached), compute job, numbers.json, figures
#   bash analysis/ileum-colon-swaps/run_all.sh figures   # numbers.json and figures from existing results/
# The compute step (00_inputs.py, 01_extract.py, 02_identity.py, 03_metaplasia.py; about 5-10 min, under 8 GB) is
# submitted with sbatch --wait. BB_PYTHON chooses the Python interpreter (default python3; pandas, pyarrow, scipy,
# scikit-learn, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/ileum-colon-swaps
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null)
(cd $A && $PY 05_fig1.py)
(cd $A && $PY 06_fig2.py)
