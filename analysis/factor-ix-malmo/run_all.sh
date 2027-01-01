#!/usr/bin/env bash
# Run the whole factor-ix-malmo analysis from the repository root.
#   bash analysis/factor-ix-malmo/run_all.sh all       # downloads (cached), step 1 on SLURM, steps 2-3, numbers, figures
#   bash analysis/factor-ix-malmo/run_all.sh figures   # numbers.json and the figures from the existing results/
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
# Downloads are cached under DATA/factor-ix-malmo/dl; extracts of the large inputs go to DATA/factor-ix-malmo/tables.
set -euo pipefail
stage="${1:-all}"
A=analysis/factor-ix-malmo
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                          # public inputs (cached)
    sbatch --wait --export=ALL $A/compute.sbatch   # step 1: Eldjarn workbook and Open Targets extracts (about 1 minute, 16 GB)
    $PY -I $A/02_assays.py                         # rs6048 on factor IX by assay; cross-platform controls; allele-coding check (seconds)
    $PY -I $A/03_vte_mr.py                         # VTE, LD, Mendelian randomization, colocalization (seconds)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/08_numbers.py
$PY -I $A/09_fig1.py
$PY -I $A/10_fig2.py
