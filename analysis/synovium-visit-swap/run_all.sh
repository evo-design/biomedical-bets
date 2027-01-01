#!/usr/bin/env bash
# Run the whole synovium-visit-swap analysis from the repository root.
#   bash analysis/synovium-visit-swap/run_all.sh all       # downloads (cached), compute job, numbers.json, figures
#   bash analysis/synovium-visit-swap/run_all.sh figures   # numbers.json and figures from existing results/
# The compute steps run in one SLURM job (sbatch --wait): run lists, read re-quantification (streams 110 runs from
# SRA; cached per run under $BB_DATA/synovium-visit-swap/salmon/, so a second run skips it), and the four analysis
# steps (minutes, under 8 GB). BB_PYTHON chooses the Python interpreter (default python3; pandas, scipy, matplotlib);
# SALMON_BIN and SRA_BIN point to salmon and sra-tools if they are not on PATH (only needed when reads are not cached);
# BB_SBATCH_ARGS passes extra sbatch options.
set -euo pipefail
stage="${1:-all}"
A=analysis/synovium-visit-swap
export BB_PYTHON="${BB_PYTHON:-python3}"
export SALMON_BIN="${SALMON_BIN:-}" SRA_BIN="${SRA_BIN:-}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --export=ALL --job-name=bb_synovium-visit-swap_compute ${BB_SBATCH_ARGS:-} $A/run_step.sbatch \
      01_runlists.py 02_quant.sh 03_identity.py 04_requant.py 05_signature.py 06_histology.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 07_numbers.py > /dev/null && $PY 08_fig1.py && $PY 09_fig2.py)
