#!/bin/bash
#SBATCH --job-name=bb_somascan-legacy-names_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=01:00:00
#SBATCH --output=data/logs/bb_somascan-legacy-names_compute_%j.log
# Steps 1-5 of analysis/somascan-legacy-names, chained in one job (about 10 minutes, under 8 GB).
# Submitted from the repository root by run_all.sh.
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/somascan-legacy-names
$PY -I $A/01_extract.py        # workbook sheets to TSV (Wang Data 36-39; Eldjarn ST2, ST19, ST21)
$PY -I $A/02_labels.py         # printed labels against Data 36, Eldjarn ST2 and the vendor menus
$PY -I $A/03_pqtl.py           # pQTL positions, calibration and the Olink line
$PY -I $A/04_rows.py           # the 11 rows, druggability values, shared metabolite-disease pairs
$PY -I -W ignore $A/05_documents.py   # later papers, GWAS Catalog records, versions, registry records
