#!/usr/bin/env bash
# Run the whole cetartiodactyl-hvem-loss analysis from the repository root.
#   bash analysis/cetartiodactyl-hvem-loss/run_all.sh all       # downloads (cached), compute steps, numbers.json, figures
#   bash analysis/cetartiodactyl-hvem-loss/run_all.sh figures   # numbers.json and figures from the existing results/
# Steps 01 to 04 run in one SLURM job (run_step.sbatch; 8 cores, 48 GB): the TOGA tables take 3 to 15 minutes, the
# whole-genome protein searches about 5 minutes per genome, and streaming the pig spleen RNA-seq run about 30 minutes
# the first time (its locus alignments are cached). Step 05 reads small JSON files and runs here.
# Set BB_PYTHON to choose the interpreter (needs pandas, pyfaidx, pysam, biopython, and matplotlib), and MINIPROT,
# BLASTN, SRA_BIN, and DATASETS if those tools are not on PATH.
set -euo pipefail
stage="${1:-all}"
A=analysis/cetartiodactyl-hvem-loss
export BB_PYTHON="${BB_PYTHON:-python3}"
PY="$BB_PYTHON"
mkdir -p "${BB_DATA:-data}/logs" data/logs $A/results $A/figures
case "$stage" in
  all)
    bash $A/fetch_data.sh
    sbatch --wait --job-name=bb_cetartiodactyl-hvem-loss_compute $A/run_step.sbatch > /dev/null
    $PY $A/05_annotation.py > /dev/null
    ;;
  figures) ;;
  *) echo "usage: $0 [all|figures]" >&2; exit 2 ;;
esac
$PY $A/06_numbers.py > /dev/null
$PY $A/07_figures.py
