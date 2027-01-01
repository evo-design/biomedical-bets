#!/usr/bin/env bash
# Run the whole jnk3-ipf-fibroblasts analysis from the repository root.
#   bash analysis/jnk3-ipf-fibroblasts/run_all.sh all       # downloads (cached), every step, numbers.json, figures 1 and 2
#   bash analysis/jnk3-ipf-fibroblasts/run_all.sh figures   # numbers.json and both figures from the existing results/
# Steps 01 to 04 run in one SLURM job (about 4 minutes and 12 GB, most of it streaming the lung atlas file), submitted with
# sbatch --wait through run_step.sbatch. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/jnk3-ipf-fibroblasts
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs $A/results
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_jnk3-ipf-fibroblasts_compute $A/run_step.sbatch \
      01_hlca_extract.py 02_hlca_analyze.py 03_bulk.py 04_mouse.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py && $PY 07_fig2.py)
