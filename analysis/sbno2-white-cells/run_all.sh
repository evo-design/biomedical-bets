#!/usr/bin/env bash
# Run the whole sbno2-white-cells analysis from the repository root.
#   bash analysis/sbno2-white-cells/run_all.sh all       # downloads (cached), steps 1-2, step 3 on SLURM, numbers, figure
#   bash analysis/sbno2-white-cells/run_all.sh figures   # numbers.json and the figure from the existing results/
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
# Downloads are cached under DATA/sbno2-white-cells/dl.
set -euo pipefail
stage="${1:-all}"
A=analysis/sbno2-white-cells
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                          # public inputs (cached)
    $PY -I $A/01_genebass.py                       # UK Biobank burden rows and pLoF variants (seconds)
    $PY -I $A/02_finngen_gene.py                   # FinnGen SBNO2 missense IVW (seconds)
    sbatch --wait --export=ALL $A/compute.sbatch   # step 3: genome-wide FinnGen null (about 2 minutes, under 2 GB)
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/04_numbers.py
$PY -I $A/05_fig1.py
