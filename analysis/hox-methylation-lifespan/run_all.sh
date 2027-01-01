#!/usr/bin/env bash
# Run the whole hox-methylation-lifespan analysis from the repository root.
#   bash analysis/hox-methylation-lifespan/run_all.sh all       # downloads (cached), SLURM compute step, numbers, figure
#   bash analysis/hox-methylation-lifespan/run_all.sh figures   # numbers.json and the figure from existing results/
# The compute step (beta matrix to parquet, then all models and tree nulls; about 5 minutes, 64 GB) runs through SLURM.
# Set BB_PYTHON to choose the interpreter (default python3; needs numpy, scipy, pandas, pyarrow, biopython, matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/hox-methylation-lifespan
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "${BB_DATA:-data}/logs"
case "$stage" in
  all)
    bash $A/fetch_data.sh                              # GEO GSE223748, Upham et al. 2019 tree, array annotation, HGNC (cached)
    sbatch --wait --export=ALL $A/compute.sbatch       # 01_prep.py and 02_models.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/03_numbers.py
$PY -I $A/04_fig1.py
