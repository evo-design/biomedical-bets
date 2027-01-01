#!/usr/bin/env bash
# Run the whole brainspan-fetal-copies analysis from the repository root.
#   bash analysis/brainspan-fetal-copies/run_all.sh all       # downloads (cached), compute job, numbers.json, figures
#   bash analysis/brainspan-fetal-copies/run_all.sh figures   # numbers.json and figures from existing results/
# The compute steps run in one SLURM job (sbatch --wait; about 30 minutes, under 48 GB). BB_PYTHON chooses the
# Python interpreter (default python3; pandas, numpy, scipy, matplotlib); BB_SBATCH_ARGS passes extra sbatch options.
set -euo pipefail
stage="${1:-all}"
A=analysis/brainspan-fetal-copies
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL --job-name=bb_brainspan-fetal-copies_compute ${BB_SBATCH_ARGS:-} $A/run_step.sbatch \
      01_matrices.py 02_coverage.py 03_alignments.py 04_impact.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py && $PY 07_fig2.py)
