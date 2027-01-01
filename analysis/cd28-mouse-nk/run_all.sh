#!/usr/bin/env bash
# Run the cd28-mouse-nk analysis from the repository root.
#   bash analysis/cd28-mouse-nk/run_all.sh all       # cached inputs, SLURM compute (~5 min), numbers, figure
#   bash analysis/cd28-mouse-nk/run_all.sh figures   # numbers.json and figure from existing results/
set -euo pipefail
stage="${1:-all}"
A=analysis/cd28-mouse-nk
DATA="${BB_DATA:-data}/cd28-mouse-nk"
PY="${BB_PYTHON:-python3}"
RSCRIPT="${BB_RSCRIPT:-Rscript}"
mkdir -p data/logs
case "$stage" in
  all)
    bash "$A/fetch_data.sh"
    if [ ! -s "$DATA/work/triana/Healthy/AB_counts.mtx.gz" ]; then
      "$RSCRIPT" "$A/00_export_triana.R" "$DATA/triana/Healthy.rds" "$DATA/work/triana/Healthy"
    fi
    if [ ! -s "$DATA/work/triana/200AB_projected/AB_counts.mtx.gz" ]; then
      "$RSCRIPT" "$A/00_export_triana.R" "$DATA/triana/200AB_projected.rds" "$DATA/work/triana/200AB_projected"
    fi
    sbatch --wait "$A/compute.sbatch"
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd "$A" && "$PY" 02_numbers.py && "$PY" 03_figures.py)
