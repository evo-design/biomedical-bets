#!/usr/bin/env bash
# Run the whole tms-young-cohort analysis from the repository root.
#   bash analysis/tms-young-cohort/run_all.sh all       # downloads (cached), gene spans, heavy step, numbers, figure
#   bash analysis/tms-young-cohort/run_all.sh figures   # numbers.json and the figure from existing results/
# Step 2 reads the two single-cell files (2.6 and 3.7 GB), the bulk series, and the GTEx TPM table and runs through
# SLURM (sbatch --wait; 4 cores and 72 GB requested; about 4 minutes, 18 GB peak). The other steps are light (one core, about a minute each).
# BB_PYTHON chooses the Python interpreter (default python3; needs anndata, pandas, numpy, scipy, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/tms-young-cohort
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh
    mkdir -p "${BB_DATA:-data}/logs"
    (cd $A && $PY 01_spans.py)                  # gene spans from GENCODE (mouse vM23, human v44)
    sbatch --wait $A/02_heavy.sbatch            # single-cell, bulk, and GTEx length-age correlations
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
(cd $A && $PY 05_numbers.py > /dev/null && $PY 06_fig1.py)
