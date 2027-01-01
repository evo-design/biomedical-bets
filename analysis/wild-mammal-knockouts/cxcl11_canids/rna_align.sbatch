#!/bin/bash
# Stream one SRA run through minimap2 (splice:sr) against the canFam4 CXCL9-11 locus and keep primary alignments with
# MAPQ >= 20. Submit from the repository root (fetch_data.sh does this):
#   sbatch --wait analysis/wild-mammal-knockouts/cxcl11_canids/rna_align.sbatch SRR20018880
# Writes $BB_DATA/wild-mammal-knockouts/cxcl11_canids/rna/<run>.bam (+ .bai) and <run>.nreads (number of reads streamed); deletes the .sra.
#SBATCH --job-name=bb_wmk_cxcl11_canids_rna
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
R=$1
OWN="${BB_DATA:-data}/wild-mammal-knockouts/cxcl11_canids"
E="${SRA_BIN:+$SRA_BIN/}"
W="$OWN/rna/tmp_$R"
REF="$OWN/rna/dog_canFam4_cxcl_locus.fa"
mkdir -p "$W"
for i in 1 2 3 4 5; do
  if curl -s -f -C - --retry 5 --retry-delay 20 -m 5400 -o "$W/$R.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$R/$R"; then break; fi
  echo "WARN download attempt $i incomplete"; sleep 20
done
[ -s "$W/$R.sra" ] || { echo "ERROR no download for $R"; exit 1; }
${E}fasterq-dump --split-spot --stdout -e 4 -t "$W" "$W/$R.sra" 2> "$W/fqd.log" \
  | tee >(awk 'NR%4==1' | wc -l > "$W/nreads.txt") \
  | ${E}minimap2 -ax splice:sr -t 6 --secondary=no "$REF" - 2> "$W/mm2.log" \
  | ${E}samtools view -b -F 0x904 -q 20 - | ${E}samtools sort -o "$OWN/rna/$R.bam" -
${E}samtools index "$OWN/rna/$R.bam"
sleep 5
N=$(cat "$W/nreads.txt")
[ "$N" -gt 0 ] || { echo "ERROR no reads streamed for $R"; exit 1; }
echo -e "$R\t$N" > "$OWN/rna/$R.nreads"
rm -rf "$W"
