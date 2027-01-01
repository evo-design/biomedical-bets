#!/usr/bin/env bash
# Run the whole tmem8b-rgma analysis from the repository root.
#   bash analysis/tmem8b-rgma/run_all.sh all       # downloads (cached), every step, numbers, figures
#   bash analysis/tmem8b-rgma/run_all.sh figures   # numbers.json and the figures from existing results/
# The Open Targets step reads about 13 GB of parquet files and needs about 25 GB of memory, so it is sent to SLURM
# (02_opentargets.sbatch, waits for the job); every other step takes seconds on one core.
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
A=analysis/tmem8b-rgma
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh static                     # study lists, Open Targets 26.12, GWAS Catalog, Ensembl (cached)
    $PY -I $A/01_scan_list.py                        # RGMA, RGMB, and HJV studies in plasma and cerebrospinal fluid
    bash $A/fetch_data.sh scan                       # their rows at five positions (cached)
    mkdir -p "${BB_DATA:-data}/logs"
    sbatch --wait --export=ALL $A/02_opentargets.sbatch   # credible sets, variants, colocalisation (about 2 minutes)
    $PY -I $A/03_catalog.py                          # GWAS Catalog rows at 9p13 for RGMA, RGMB, and HJV (about 1 minute)
    $PY -I $A/04_tables.py                           # tables behind the numbers and figures (seconds)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/05_numbers.py
$PY -I $A/06_fig1.py
$PY -I $A/07_fig2.py
