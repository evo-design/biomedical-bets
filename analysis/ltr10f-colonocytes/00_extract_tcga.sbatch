#!/bin/bash
#SBATCH --job-name=bb_ltr10f-colonocytes_tcga_extract
# The partitions are specific to our cluster; change or drop them elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch analysis/ltr10f-colonocytes/00_extract_tcga.sbatch
# Streams the 143.6 GB TCGA scATAC cancer archive once and keeps only the colon adenocarcinoma (COAD) fragment files.
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
DL="${BB_DATA:-data}/ltr10f-colonocytes/dl"
OUT="$DL/tcga_coad"
mkdir -p "$OUT"
if [ -s "$OUT/done.txt" ]; then echo "already extracted"; exit 0; fi
tar -I pigz -xf "$DL/tcga/Cancer_scATACseq_data.tar.gz" -C "$OUT" --wildcards '*scATAC_COAD_*.fragments.tsv.gz' \
  '*scATAC_COAD_*.fragments.tsv.gz.tbi'
find "$OUT" -name '*.fragments.tsv.gz' -type f | sort > "$OUT/done.txt"
cat "$OUT/done.txt"
