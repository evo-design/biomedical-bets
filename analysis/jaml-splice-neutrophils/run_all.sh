#!/usr/bin/env bash
# Run the whole jaml-splice-neutrophils analysis from the repository root.
#   bash analysis/jaml-splice-neutrophils/run_all.sh all       # downloads (cached), steps 1-2, numbers, figure
#   bash analysis/jaml-splice-neutrophils/run_all.sh figures   # numbers.json and the figure from the existing results/
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
# Downloads are cached under DATA/jaml-splice-neutrophils/dl. Every step takes seconds; no SLURM job is needed.
set -euo pipefail
stage="${1:-all}"
A=analysis/jaml-splice-neutrophils
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh          # public inputs (cached; about 10 MB)
    $PY -I $A/01_ukb.py            # UK Biobank (Genebass) burden rows, named variants, pLoF IVW
    $PY -I $A/02_replication.py    # MVP and FinnGen lookups, VEP/gnomAD annotation, exons, UniProt, HPA
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/03_numbers.py
$PY -I $A/04_fig1.py
