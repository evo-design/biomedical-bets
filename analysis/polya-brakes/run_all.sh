#!/usr/bin/env bash
# Run the whole polya-brakes analysis from the repository root.
#   bash analysis/polya-brakes/run_all.sh all       # downloads (cached), every step, numbers.json, figures
#   bash analysis/polya-brakes/run_all.sh figures   # numbers.json and figures from the existing results/
# SLURM steps are submitted with sbatch --wait through run_step.sbatch. Snaptron responses are cached under
# $BB_DATA/polya-brakes/snaptron/, so a second run does not query the web API again.
# Set BB_PYTHON to choose the interpreter (default python3).
set -euo pipefail
stage="${1:-all}"
A=analysis/polya-brakes
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p data/logs
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_polya-brakes_01 $A/run_step.sbatch 01_gene_models.py
    sbatch --wait --job-name=bb_polya-brakes_02 $A/run_step.sbatch 02_fetch_snaptron.py
    sbatch --wait --job-name=bb_polya-brakes_03 $A/run_step.sbatch 03_gencode_census.py
    sbatch --wait --job-name=bb_polya-brakes_04 --mem=32G $A/run_step.sbatch 04_junction_census.py
    $PY $A/06_census_filters.py
    $PY $A/05_nmd_test.py
    sbatch --wait --job-name=bb_polya-brakes_07 $A/run_step.sbatch 07_living_tissue.py
    $PY $A/07b_concordance.py
    $PY $A/08_leads.py
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/10_numbers.py
$PY $A/09_figures.py
