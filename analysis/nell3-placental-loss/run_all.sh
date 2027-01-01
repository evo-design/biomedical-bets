#!/usr/bin/env bash
# Run the whole nell3-placental-loss analysis from the repository root.
#   bash analysis/nell3-placental-loss/run_all.sh all       # downloads (cached), step 01 through SLURM, summaries, numbers, figure
#   bash analysis/nell3-placental-loss/run_all.sh figures   # numbers.json and the figure from the existing results/
# Step 01 is submitted with sbatch --wait (16 cores, 64 GB, about 30 to 40 minutes). Without SLURM, run it directly:
#   python3 analysis/nell3-placental-loss/00_queries.py && (cd analysis/nell3-placental-loss && python3 01_compute.py)
# Tools on PATH: blastp, makeblastdb, tblastn (BLAST+ 2.17), hmmscan and hmmpress (HMMER 3.4), miniprot 0.18, seqkit.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/nell3-placental-loss
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL $A/01_compute.sbatch
    (cd $A && $PY 02_summarize.py)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 03_numbers.py && $PY 04_fig1.py)
