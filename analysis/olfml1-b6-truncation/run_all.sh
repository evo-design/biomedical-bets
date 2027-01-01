#!/usr/bin/env bash
# Run the whole olfml1-b6-truncation analysis from the repository root.
#   bash analysis/olfml1-b6-truncation/run_all.sh all       # downloads (cached), every step, numbers.json, figure 1
#   bash analysis/olfml1-b6-truncation/run_all.sh figures   # numbers.json and figure 1 from the existing results/
# Every step reads a few MB (plus three MGI reports) and runs in a few minutes on one core (local alignments of the
# three coding exons in 20 gene regions with Biopython), so there are no SLURM steps. Set BB_PYTHON to choose the
# interpreter (default python3; needs Biopython, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/olfml1-b6-truncation
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    $PY $A/01_olfml1.py > /dev/null
    $PY $A/02_records.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py > /dev/null
$PY $A/04_fig1.py
