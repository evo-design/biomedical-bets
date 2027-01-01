#!/usr/bin/env bash
# Run the whole mole-rat-loss-calls analysis from the repository root.
#   bash analysis/mole-rat-loss-calls/run_all.sh all       # downloads (cached), alignments on SLURM, numbers, figure
#   bash analysis/mole-rat-loss-calls/run_all.sh figures   # numbers.json and the figure from the existing results/
# BB_PYTHON chooses the Python interpreter (default python3; needs pandas, numpy, and matplotlib) and MINIPROT the
# miniprot binary (default miniprot on PATH; version 0.18-r281 was used). The compute job takes about 10 minutes.
set -euo pipefail
stage="${1:-all}"
A=analysis/mole-rat-loss-calls
export BB_PYTHON="${BB_PYTHON:-python3}"
export MINIPROT="${MINIPROT:-miniprot}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh               # public inputs (cached)
    sbatch --wait $A/compute.sbatch     # 01_queries.py, miniprot on four assemblies, 02_parse.py, 03_annotation.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 04_numbers.py > /dev/null && $PY 05_fig1.py)
