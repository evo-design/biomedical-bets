#!/usr/bin/env bash
# Run the whole primate-phylop-paralogs analysis from the repository root.
#   bash analysis/primate-phylop-paralogs/run_all.sh all       # downloads (cached), steps 01 to 08 through SLURM, numbers, figures
#   bash analysis/primate-phylop-paralogs/run_all.sh figures   # numbers.json and both figures from the existing results/
# Set BB_PYTHON to choose the interpreter (default python3; needs pandas, scipy, pyBigWig, pysam, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/primate-phylop-paralogs
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/compute.sbatch > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
cd $A
$PY 09_numbers.py > /dev/null
$PY 10_fig1.py
$PY 11_fig2.py
