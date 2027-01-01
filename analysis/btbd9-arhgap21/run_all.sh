#!/usr/bin/env bash
# Run the whole btbd9-arhgap21 analysis from the repository root.
#   bash analysis/btbd9-arhgap21/run_all.sh all       # downloads (cached), compute steps on SLURM, numbers.json, figure
#   bash analysis/btbd9-arhgap21/run_all.sh figures   # numbers.json and the figure from the existing results/
# BB_PYTHON chooses the interpreter (default python3; needs pandas, numpy, scipy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/btbd9-arhgap21
PY="${BB_PYTHON:-python3}"
case "$stage" in
  all)
    bash $A/fetch_data.sh                                            # public inputs (cached)
    mkdir -p data/logs
    BB_PYTHON="$PY" sbatch --wait --export=ALL $A/run_step.sbatch    # steps 1-5 (about 5 minutes)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/06_numbers.py
$PY -I $A/07_fig1.py
