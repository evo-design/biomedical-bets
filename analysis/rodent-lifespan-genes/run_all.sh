#!/usr/bin/env bash
# Run the whole rodent-lifespan-genes analysis from the repository root.
#   bash analysis/rodent-lifespan-genes/run_all.sh all       # downloads (cached), SLURM compute step, numbers, figure
#   bash analysis/rodent-lifespan-genes/run_all.sh figures   # numbers.json and the figure from existing results/
# The compute step (extract Salmon tables, counts, 200 tree-simulated traits per tissue, phylogenetic regression, and
# Table S2 of Lu et al. 2022; about 15 minutes, 32 GB) runs through SLURM.
# Set BB_PYTHON to choose the interpreter (default python3; needs numpy, scipy, pandas, openpyxl, biopython, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/rodent-lifespan-genes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs "${BB_DATA:-data}/logs"   # compute.sbatch writes its log to data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                              # GEO GSE190756 and GSE181413, Lu et al. 2022 Table S2, AnAge, Upham tree (cached)
    sbatch --wait --export=ALL $A/compute.sbatch       # 01_extract.py, 02_counts.py, 03_lu_table.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/04_numbers.py
$PY -I $A/05_fig1.py
