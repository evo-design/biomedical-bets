#!/usr/bin/env bash
# Run the whole aav-trial-terminations analysis from the repository root.
#   bash analysis/aav-trial-terminations/run_all.sh all       # download (cached), selection, analysis, numbers, figure
#   bash analysis/aav-trial-terminations/run_all.sh figures   # numbers.json and the figure from existing results/
# The whole run takes under a minute and well under 1 GB of memory (one core), so every step runs in the calling shell;
# run_step.sbatch sends a single step to SLURM if needed. Set BB_PYTHON to choose the interpreter (default python3).
# Scripts that read downloaded registry records run with -I (isolated mode). No step draws random numbers.
# Curated input read by step 03: review_records.tsv (one row per closed, stopped or unknown-status record; coded by a
# language model, see README).
set -euo pipefail
stage="${1:-all}"
A=analysis/aav-trial-terminations
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY -I $A/02_parse_select.py
    $PY -I $A/03_analysis.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/04_numbers.py
$PY -I $A/05_fig1.py
