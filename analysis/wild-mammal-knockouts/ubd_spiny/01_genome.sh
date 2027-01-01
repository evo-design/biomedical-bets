#!/usr/bin/env bash
# Search one genome for FAT10 (Ubd) and the region around it. Called by 01_search.sbatch, one genome per call.
#   bash analysis/wild-mammal-knockouts/ubd_spiny/01_genome.sh <label> <threads>
# Steps, on the uncompressed assembly in a scratch folder that is deleted at the end:
#   1. miniprot 0.18: mouse FAT10, human FAT10, and mouse GABA-B receptor 1 (Gabbr1) aligned to the whole genome.
#   2. BLAST+ tblastn: mouse and human FAT10 against the whole genome, to catch any FAT10-like coding fragment.
#   3. BLAST+ dc-megablast: the 4.5 kb mouse Ubd region (exon 1, intron, exon 2, and flanks) against the whole
#      genome, to find the Ubd locus even where its coding sequence is gone.
#   4. The best-scoring locus of step 3, padded by 15 kb on each side, saved as FASTA for 02_locus.py.
# Outputs go to ${BB_DATA:-data}/wild-mammal-knockouts/ubd_spiny/search/<label>/.
set -euo pipefail
label="$1"; t="${2:-4}"
A=analysis/wild-mammal-knockouts/ubd_spiny
D="${BB_DATA:-data}/wild-mammal-knockouts/ubd_spiny"
MP="${MINIPROT:-miniprot}"
BL="${BLAST_BIN:+$BLAST_BIN/}"
SAM="${SAMTOOLS:-samtools}"
PY="${BB_PYTHON:-python3}"
G="$D/dl/genomes/$label.fna.gz"
O="$D/search/$label"
S="$D/scratch/$label"
[ -s "$G" ] || { echo "missing genome $G" >&2; exit 1; }
rm -rf "$S"; mkdir -p "$S" "$O"
echo "$(date +%T) $label start"
zcat "$G" > "$S/genome.fa"
"$MP" -t "$t" -N 50 -p 0.3 --outs=0.3 --outc=0.2 --gff --aln --trans "$S/genome.fa" "$D/queries.faa" > "$O/miniprot.out.tmp"
mv "$O/miniprot.out.tmp" "$O/miniprot.out"
echo "$(date +%T) $label miniprot done"
"${BL}makeblastdb" -in "$S/genome.fa" -dbtype nucl -out "$S/db" -max_file_sz 4GB > "$S/makeblastdb.log"
"${BL}tblastn" -query "$D/ubd.faa" -db "$S/db" -evalue 1e-5 -seg no -num_threads "$t" -max_target_seqs 50 \
  -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore sframe qlen sseq stitle" > "$O/tblastn.tsv.tmp"
mv "$O/tblastn.tsv.tmp" "$O/tblastn.tsv"
"${BL}blastn" -task dc-megablast -query "$D/dl/ensembl/mm39_chr17_37503500_37508000.fa" -db "$S/db" -lcase_masking \
  -dust yes -evalue 1e-10 -num_threads "$t" -max_target_seqs 20 \
  -outfmt "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore stitle" > "$O/blastn_region.tsv.tmp"
mv "$O/blastn_region.tsv.tmp" "$O/blastn_region.tsv"
echo "$(date +%T) $label blast done"
region=$("$PY" "$A/01_pick_locus.py" "$O/blastn_region.tsv" 15000)
echo "$label locus $region"
"$SAM" faidx "$S/genome.fa"
"$SAM" faidx "$S/genome.fa" "$region" > "$O/locus.fa.tmp"
mv "$O/locus.fa.tmp" "$O/locus.fa"
rm -rf "$S"
echo "$(date +%T) $label done"
