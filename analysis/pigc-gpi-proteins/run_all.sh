#!/usr/bin/env bash
# Run the whole pigc-gpi-proteins analysis from the repository root.
#   bash analysis/pigc-gpi-proteins/run_all.sh all       # downloads (cached), every step, numbers, figures
#   bash analysis/pigc-gpi-proteins/run_all.sh figures   # numbers.json and the figures from existing results/
# The Open Targets step reads about 6 GB of parquet files and needs more memory than a login node allows, so it is
# sent to SLURM (02_opentargets.sbatch, waits for the job); every other step takes seconds to a minute on one core.
# With an empty download cache, the Olink reads in fetch_data.sh scan (287 files) can take an hour or more when the
# EBI FTP server refuses connections.
# Set BB_PYTHON to choose the interpreter (default python3) and BB_TABIX for the tabix binary used by fetch_data.sh.
set -euo pipefail
stage="${1:-all}"
A=analysis/pigc-gpi-proteins
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
case "$stage" in
  all)
    bash $A/fetch_data.sh static                     # study lists, UniProt, Lee 2020, Open Targets, catalog, Ensembl, eQTLGen
    $PY -I $A/00_lee_table.py                        # Table 1 of Lee et al. 2020 (56 GPI-anchored proteins)
    $PY -I $A/01_sets.py                             # Olink panel, GPI annotation, read set (seed 29)
    bash $A/fetch_data.sh scan                       # Olink rows at rs1063412 for the read set (cached)
    bash $A/fetch_data.sh a2d                        # alpha2delta-1 (Niu et al.) and alpha2delta-3 (AGES) rows (cached)
    mkdir -p "${BB_DATA:-data}/logs"
    sbatch --wait --export=ALL $A/02_opentargets.sbatch   # credible sets near PIGC and CLPP (a few minutes)
    $PY -I $A/03_catalog.py                          # GWAS Catalog rows near PIGC (about 1 minute)
    $PY -I $A/04_plasma.py                           # UK Biobank Olink effects, tests, alpha2delta and eQTL tables
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/05_numbers.py
$PY -I $A/06_fig1.py
$PY -I $A/07_fig2.py
