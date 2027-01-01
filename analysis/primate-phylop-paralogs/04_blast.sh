#!/usr/bin/env bash
# Step 04. Genomic copies of each exon: discontiguous megablast of the exon sequence against hg38 (primary chromosomes and
# unplaced/random contigs; alt and fix contigs excluded). Builds the BLAST database once under DATA/.../blast/.
# Needs BLAST+ (blastn, makeblastdb; on PATH or in BLAST_BIN) and samtools (SAMTOOLS); 16 threads.
set -euo pipefail
DATA="${BB_DATA:-data}"; PUBLIC="${BB_PUBLIC:-$DATA/public}"
B="$DATA/primate-phylop-paralogs/blast"
BIN="${BLAST_BIN:-$(dirname "$(command -v blastn)")}"
[ -x "$BIN/blastn" ] || { echo "04_blast: blastn not found (set BLAST_BIN)" >&2; exit 1; }
mkdir -p "$B"
if [ ! -s "$B/hg38_noalt.nsq" ] && [ ! -s "$B/hg38_noalt.00.nsq" ]; then
  grep -v -E '_alt|_fix' "$PUBLIC/hg38/hg38.fa.fai" | cut -f1 > "$B/keep_contigs.txt"
  "${SAMTOOLS:-samtools}" faidx "$PUBLIC/hg38/hg38.fa" -r "$B/keep_contigs.txt" > "$B/hg38_noalt.fa"
  "$BIN/makeblastdb" -in "$B/hg38_noalt.fa" -dbtype nucl -out "$B/hg38_noalt" -parse_seqids > "$B/makeblastdb.log"
  rm -f "$B/hg38_noalt.fa"
fi
"$BIN/blastn" -task dc-megablast -query "$B/queries.fa" -db "$B/hg38_noalt" -evalue 1e-5 -max_target_seqs 50 -max_hsps 5 \
  -num_threads "${SLURM_CPUS_PER_TASK:-4}" -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen" \
  -out "$B/hits.tsv.tmp"
[ -s "$B/hits.tsv.tmp" ] || { echo "04_blast: no hits written" >&2; exit 1; }
sort -k1,1V -k10,10gr -k2,2 -k7,7n "$B/hits.tsv.tmp" > "$B/hits.tsv"; rm -f "$B/hits.tsv.tmp"
echo "04_blast: $(wc -l < "$B/hits.tsv") hits"
