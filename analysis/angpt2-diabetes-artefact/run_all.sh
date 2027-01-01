#!/usr/bin/env bash
# Run the whole angpt2-diabetes-artefact analysis from the repository root.
#   bash analysis/angpt2-diabetes-artefact/run_all.sh all       # downloads (cached), steps 1-5, numbers, figure
#   bash analysis/angpt2-diabetes-artefact/run_all.sh figures   # numbers.json and the figure from existing results/
# Every step is light (seconds, one core, under 0.5 GB), so nothing is sent to SLURM.
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
A=analysis/angpt2-diabetes-artefact
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh               # public inputs (cached; a few MB)
    $PY -I $A/01_angpt2_sets.py         # the 13 Open Targets credible sets of the UKB-PPP ANGPT2 study
    $PY -I $A/02_finngen_coloc.py       # FinnGen R12 type 2 diabetes at rs4841133 and colocalisation
    $PY -I $A/03_panukbb.py             # Pan-UK Biobank type 2 diabetes and HbA1c at rs4841133
    $PY -I $A/04_allelic_series.py      # Wald ratios at gene-proximal ANGPT2 leads, IVW, heterogeneity
    $PY -I $A/05_shared_variant.py      # every credible set containing rs4841133; distances; LD with rs4841132
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/08_numbers.py
$PY -I $A/09_fig1.py
