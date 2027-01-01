#!/usr/bin/env bash
# Run the mtap-purity analysis from the repository root.
#   bash analysis/mtap-purity/run_all.sh all       # downloads (cached), extraction, gene scan, statistics, numbers, figures
#   bash analysis/mtap-purity/run_all.sh figures   # numbers.json and figures from the existing results/
# Every step is single-core and under 2 GB of memory; the extraction and the gene scan stream large text files and are
# limited by disk reads (about 3 and 9 minutes on our shared file system). Set USE_SLURM=1 to run those two steps as
# one SLURM job (run_step.sbatch) instead of locally. Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/mtap-purity
export BB_PYTHON="${BB_PYTHON:-python3}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    if [ "${USE_SLURM:-0}" = "1" ]; then
      sbatch --wait --job-name="${BB_JOB_NAME:-bb_mtap-purity_extract}" $A/run_step.sbatch
    else
      $PY $A/01_extract_tcga.py
      $PY $A/02_gene_scan.py
    fi
    $PY $A/03_analysis.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/04_numbers.py
$PY $A/05_fig1.py
$PY $A/06_fig2.py
echo "done: $A/numbers.json, $A/figures/fig1.png, $A/figures/fig2.png"
