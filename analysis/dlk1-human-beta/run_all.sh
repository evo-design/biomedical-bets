#!/usr/bin/env bash
# Run the dlk1-human-beta analysis from the repository root.
#   bash analysis/dlk1-human-beta/run_all.sh all       # downloads (cached), one compute job, numbers, figure
#   bash analysis/dlk1-human-beta/run_all.sh figures   # numbers.json and the figure from existing results/
set -euo pipefail
MODE="${1:-all}"
A=analysis/dlk1-human-beta
J=bb_dlk1-human-beta
export BB_PYTHON="${BB_PYTHON:-python3}"
mkdir -p data/logs "$A/results" "$A/figures"
case "$MODE" in
  all)
    bash "$A/fetch_data.sh"
    sbatch --wait --job-name="${BB_JOB_NAME:-${J}_compute}" --export=ALL "$A/run_step.sbatch" \
        01_baron.py 02_qiu2017.py 03_cellxgene.py 04_hpa.py 04b_registry.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: run_all.sh [all|figures]" >&2; exit 2 ;;
esac
cd "$A"
"$BB_PYTHON" 05_numbers.py > /dev/null
"$BB_PYTHON" 06_fig1.py
echo "done: $A/numbers.json, $A/figures/fig1.png"
