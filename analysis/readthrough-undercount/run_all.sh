#!/usr/bin/env bash
# Run the whole readthrough-undercount analysis from the repository root.
#   bash analysis/readthrough-undercount/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/readthrough-undercount/run_all.sh figures   # numbers.json and figures from the existing results/
# The compute steps run in one SLURM job (sbatch --wait). Set BB_PYTHON to choose the interpreter (default python3)
# and SRA_BIN to the folder holding fastq-dump and minimap2. The four SRA alignments are cached under
# DATA/readthrough-undercount/aln (about 6 GB); delete that folder to redo them (about an hour).
set -euo pipefail
stage="${1:-all}"
A=analysis/readthrough-undercount
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait $A/compute.sbatch
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/08_numbers.py
$PY $A/09_figures.py
