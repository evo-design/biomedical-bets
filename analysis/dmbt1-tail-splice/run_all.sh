#!/usr/bin/env bash
# Run the whole dmbt1-tail-splice analysis from the repository root.
#   bash analysis/dmbt1-tail-splice/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/dmbt1-tail-splice/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 06 run in one SLURM job (about 5 minutes on one core), submitted with sbatch --wait through
# run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3; needs pandas, scipy, matplotlib, pysam
# and Biopython).
set -euo pipefail
stage="${1:-all}"
A=analysis/dmbt1-tail-splice
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name="${BB_JOB_NAME:-bb_dmbt1-tail-splice_compute}" $A/run_step.sbatch \
      01_junctions.py 02_fetch_meta.py 03_census.py 04_long_reads.py 05_frame.py 06_peptides.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/07_numbers.py > /dev/null
$PY $A/08_fig1.py
$PY $A/09_fig2.py
