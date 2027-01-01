#!/usr/bin/env bash
# Run the whole oskm-clock-polarity analysis from the repository root.
#   bash analysis/oskm-clock-polarity/run_all.sh all       # download (cached), clocks and background correction
#                                                          # (SLURM), numbers.json, figures
#   bash analysis/oskm-clock-polarity/run_all.sh figures   # numbers.json and figures from the existing results/
# The heavy step (01-02, about 15 minutes, 48 GB) is submitted with sbatch --wait (run_step1.sbatch); set
# BB_NO_SLURM=1 to run it in this shell instead.
# BB_PYTHON chooses the interpreter (default python3; needs pandas, numpy, scipy, scikit-learn, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/oskm-clock-polarity
PY="${BB_PYTHON:-python3}"
export BB_PYTHON="$PY"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p data/logs
    if [ "${BB_NO_SLURM:-0}" = "1" ]; then
      $PY $A/01_clocks.py          # Hannum age CpGs, polarity-specific clocks, clock deltas, methylation shifts
      $PY $A/02_background.py      # background-corrected changes with blood and dermis age references
    else
      sbatch --wait $A/run_step1.sbatch
    fi
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/03_numbers.py
$PY $A/04_fig1.py
$PY $A/05_fig2.py
