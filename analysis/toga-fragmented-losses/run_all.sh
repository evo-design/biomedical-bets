#!/usr/bin/env bash
# Run the whole toga-fragmented-losses analysis from the repository root.
#   bash analysis/toga-fragmented-losses/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/toga-fragmented-losses/run_all.sh figures   # numbers.json and figures from the existing results/
# The protein alignments run through SLURM (sbatch --wait). BB_PYTHON chooses the Python interpreter (default python3)
# and BB_MINIPROT the miniprot binary (default: miniprot on PATH; version 0.18 was used).
set -euo pipefail
stage="${1:-all}"
A=analysis/toga-fragmented-losses
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    (cd $A && $PY 01_toga_pairs.py)
    (cd $A && $PY 02_newer_prep.py)
    sbatch --wait $A/03_newer_assemblies.sbatch
    (cd $A && $PY 04_newer_analyze.py)
    (cd $A && $PY 05_refseq_check.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 06_numbers.py)
(cd $A && $PY 07_fig1.py)
(cd $A && $PY 08_fig2.py)
