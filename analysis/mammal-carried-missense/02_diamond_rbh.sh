#!/usr/bin/env bash
# Forward (human MANE Select proteins of the gene set -> each mammal proteome) and reverse (the forward hits -> all human
# MANE Select proteins) DIAMOND searches, for reciprocal best hits.
# Settings: --sensitive, e-value 1e-5, 5 targets forward and 3 reverse. Restricting the forward queries to the gene set
# and the reverse queries to the forward hits does not change any best hit used downstream: each query is searched
# against the full database on its own.
# Usage: 02_diamond_rbh.sh <threads>; DIAMOND points to the diamond binary (default: diamond on PATH).
set -euo pipefail
A=analysis/mammal-carried-missense
DATA="${BB_DATA:-data}/mammal-carried-missense"
D="${DIAMOND:-$(command -v diamond)}"
T="${1:-8}"
P=$DATA/work/proteomes
O=$DATA/work/diamond
mkdir -p $O
# human queries restricted to the gene set
awk 'NR==FNR {g[$1]=1; next} /^>/ {split($0, h, "|"); keep = (h[2] in g)} keep' $A/genes.txt $P/HUMAN_MANE.faa > $P/HUMAN_GENESET.faa
echo "gene-set query proteins: $(grep -c '^>' $P/HUMAN_GENESET.faa)"
[ -s $P/HUMAN_MANE.dmnd ] || { $D makedb --in $P/HUMAN_MANE.faa -d $P/HUMAN_MANE.tmp --quiet && mv $P/HUMAN_MANE.tmp.dmnd $P/HUMAN_MANE.dmnd; }
for fa in $(ls $P/*.collapsed.faa | sort); do
  tag=$(basename $fa .collapsed.faa)
  if [ -s $O/$tag.rev.tsv ]; then echo "done $tag"; continue; fi
  echo "run $tag $(date)"
  $D makedb --in $fa -d $O/$tag --quiet
  $D blastp -q $P/HUMAN_GENESET.faa -d $O/$tag.dmnd --sensitive --max-target-seqs 5 --evalue 1e-5 -p $T --quiet \
     --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore qstart qend sstart send -o $O/$tag.fwd.tsv.tmp
  mv $O/$tag.fwd.tsv.tmp $O/$tag.fwd.tsv
  [ -s $O/$tag.fwd.tsv ] || { echo "ERROR empty forward output for $tag"; exit 1; }
  awk -F'\t' 'NR==FNR {h[$2]=1; next} /^>/ {id = substr($1, 2); keep = (id in h)} keep' $O/$tag.fwd.tsv $fa > $O/$tag.revq.faa
  $D blastp -q $O/$tag.revq.faa -d $P/HUMAN_MANE.dmnd --sensitive --max-target-seqs 3 --evalue 1e-5 -p $T --quiet \
     --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore qstart qend sstart send -o $O/$tag.rev.tsv.tmp
  mv $O/$tag.rev.tsv.tmp $O/$tag.rev.tsv
  [ -s $O/$tag.rev.tsv ] || { echo "ERROR empty reverse output for $tag"; exit 1; }
  rm -f $O/$tag.dmnd $O/$tag.revq.faa
done
echo "diamond finished $(date)"
