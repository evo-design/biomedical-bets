#!/bin/bash
# Stream one SRA run through minimap2 (splice:sr) against the pig Sscrofa11.1 PANK4-to-MMEL1 locus written by
# 02_locus.py, keeping primary alignments with MAPQ >= 20. Then realign the reads kept there to the whole Sscrofa11.1
# genome, so that 04_rna.py can drop reads whose best genome alignment lies elsewhere (reads from repeats such as pig
# SINEs align to the locus copy when the locus is the only reference). Called from run_step.sbatch (or submit it alone
# from the repository root):
#   sbatch --wait analysis/cetartiodactyl-hvem-loss/rna_align.sbatch SRR35488144
# Writes $BB_DATA/cetartiodactyl-hvem-loss/rna/<run>.bam (+ .bai), <run>.nreads (reads streamed), and <run>.genome.tsv
# (read name, sequence id, position, and MAPQ of the primary whole-genome alignment of each read in the BAM);
# deletes the .sra.
# Tools: fasterq-dump, minimap2, and samtools (set SRA_BIN to their directory if they are not on PATH).
#SBATCH --job-name=bb_cetartiodactyl-hvem-loss_rna
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
R=$1
OWN="${BB_DATA:-data}/cetartiodactyl-hvem-loss"
E="${SRA_BIN:+$SRA_BIN/}"
REF="$OWN/loci/pig_locus.fa"
[ -s "$REF" ] || { echo "ERROR missing $REF (run 02_locus.py first)"; exit 1; }
GENOME="$OWN/ncbi/GCF_000003025.6/genomic.fna"
[ -s "$GENOME" ] || { echo "ERROR missing $GENOME (run fetch_data.sh first)"; exit 1; }
W="$OWN/rna/tmp_$R"
mkdir -p "$W"
if [ -s "$OWN/rna/$R.bam" ] && [ -s "$OWN/rna/$R.nreads" ]; then
  echo "have $OWN/rna/$R.bam"
else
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
fi
if [ -s "$OWN/rna/$R.genome.tsv" ]; then echo "have $OWN/rna/$R.genome.tsv"; rm -rf "$W"; exit 0; fi
# whole-genome check of the reads kept at the locus (mates named /1 and /2; minimap2 aligns two mates that sit next to
# each other in the sorted BAM as a pair and writes them under the bare name, which 04_rna.py handles)
${E}samtools fastq -N "$OWN/rna/$R.bam" 2> "$W/fastq.log" > "$W/locus_reads.fq"
[ -s "$W/locus_reads.fq" ] || { echo "ERROR no reads extracted from $OWN/rna/$R.bam"; exit 1; }
${E}minimap2 -ax splice:sr -t 8 --secondary=no "$GENOME" "$W/locus_reads.fq" 2> "$W/mm2_genome.log" \
  | ${E}samtools view -F 0x904 - | awk -v OFS='\t' '{print $1, $3, $4, $5}' > "$W/genome.tsv"
grep -q "Real time" "$W/mm2_genome.log" || { echo "ERROR minimap2 did not finish"; cat "$W/mm2_genome.log"; exit 1; }
[ -s "$W/genome.tsv" ] || { echo "ERROR no genome alignments"; exit 1; }
mv "$W/genome.tsv" "$OWN/rna/$R.genome.tsv"
rm -rf "$W"
