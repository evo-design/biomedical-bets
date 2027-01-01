#!/usr/bin/env bash
# Run the whole guinea-pig-dcr3 analysis from the repository root.
#   bash analysis/guinea-pig-dcr3/run_all.sh all       # downloads (cached), alignments on SLURM, numbers, figure
#   bash analysis/guinea-pig-dcr3/run_all.sh figures   # numbers.json and the figure from the existing results/
# BB_PYTHON chooses the Python interpreter (default python3; needs pandas, numpy, and matplotlib); MINIPROT, DIAMOND,
# MINIMAP2, SAMTOOLS, and FASTQ_DUMP choose the binaries (default: on PATH). The compute job takes about 10 minutes.
set -euo pipefail
stage="${1:-all}"
A=analysis/guinea-pig-dcr3
export BB_PYTHON="${BB_PYTHON:-python3}"
export MINIPROT="${MINIPROT:-miniprot}" DIAMOND="${DIAMOND:-diamond}" MINIMAP2="${MINIMAP2:-minimap2}" SAMTOOLS="${SAMTOOLS:-samtools}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh               # public inputs (cached)
    sbatch --wait $A/compute.sbatch     # 01-06: queries, miniprot on 17 assemblies, reverse search, calls, TOGA, RefSeq, RNA-seq
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 07_numbers.py > /dev/null && $PY 08_figures.py)
