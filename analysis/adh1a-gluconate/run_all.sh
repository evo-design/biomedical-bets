#!/usr/bin/env bash
# Run the whole adh1a-gluconate analysis from the repository root.
#   bash analysis/adh1a-gluconate/run_all.sh all       # downloads (cached), study selection, steps 2-7, numbers, figures
#   bash analysis/adh1a-gluconate/run_all.sh figures   # numbers.json and figures from the existing results/
# Step 2 runs on SLURM (sbatch --wait). Set BB_PYTHON to choose the interpreter (default python3; needs pandas,
# pyarrow, scipy, pysam, pyfaidx, and matplotlib).
set -euo pipefail
stage="${1:-all}"
A=analysis/adh1a-gluconate
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh                 # public inputs (cached); runs 01_select.py and 00_fetch_rows.py
    sbatch --wait $A/compute.sbatch       # 02_ot_extract.py: Open Targets credible sets with the two alleles
    $PY -I $A/03_profile.py               # sugar acids, sugars, and sugar alcohols across cohorts
    $PY -I $A/04_metsim.py                # METSIM metabolome-wide scans
    $PY -I $A/05_region.py                # regional lead in CLSA and GCKD urine
    $PY -I $A/06_gene.py                  # exon 7, codon 294, NAD sites, mouse orthologs, tissue RNA
    $PY -I $A/07_ot_classify.py           # classes of the Open Targets credible sets
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY -I $A/08_numbers.py
$PY -I $A/09_fig1.py
$PY -I $A/10_fig2.py
