#!/bin/bash
#SBATCH --job-name=bb_wmk_angptl3_rousettes_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=02:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_wmk_angptl3_rousettes_compute_%j.log
# The compute steps of analysis/wild-mammal-knockouts/angptl3_rousettes, submitted from the repository root by run_all.sh (sbatch --wait):
#   01_toga.py      TOGA calls for ANGPTL3, ANGPTL8, and DOCK7 in 64 bat assemblies, and the fruit bat mutations
#   miniprot        the seven query proteins aligned to each of the five genomes (genome-wide, 8 threads)
#   02_regions.py   the DOCK7 locus +/- 100 kb cut from each genome, then aligned again with relaxed settings
#   03_locus.py     ANGPTL3 inside DOCK7, and ANGPTL8, in each genome
#   BLASTP          human ANGPTL3 against the RefSeq protein models of three assemblies
#   04_refseq.py    ANGPTL models in each annotation and the best ANGPTL3 hits
# About 15 minutes in all; peak memory about 20 GB (miniprot indexing a bat genome).
set -euo pipefail
A=analysis/wild-mammal-knockouts/angptl3_rousettes
DATA="${BB_DATA:-data}"
DL="$DATA/wild-mammal-knockouts/angptl3_rousettes/dl"
OUT="$DATA/wild-mammal-knockouts/angptl3_rousettes/miniprot"
BL="$DATA/wild-mammal-knockouts/angptl3_rousettes/blast"
BIN="${BIN:-$(dirname "$(command -v miniprot)")}"   # directory holding miniprot 0.18 and BLAST+ (makeblastdb, blastp)
PY="${BB_PYTHON:-python3}"
mkdir -p "$OUT" "$BL"
(cd "$A" && $PY 01_toga.py)
: > "$OUT/queries.faa"
while IFS=$'\t' read -r label src acc note; do
  case "$label" in "#"*|"") continue ;; esac
  echo ">$label" >> "$OUT/queries.faa"
  grep -v '^>' "$DL/queries/$acc.fasta" | tr -d '\n' | fold -w 80 >> "$OUT/queries.faa"
  echo >> "$OUT/queries.faa"
done < "$A/queries.tsv"
"$BIN/miniprot" --version
while IFS=$'\t' read -r label group family acc dir note; do
  case "$label" in "#"*|"") continue ;; esac
  echo "miniprot $label $(date +%T)"
  d="$OUT/$label"; mkdir -p "$d"
  "$BIN/miniprot" -t8 --gff -N 10 -p 0.2 --outs=0.2 "$DL/genomes/$acc.fna.gz" "$OUT/queries.faa" > "$d/gw.gff.tmp" 2> "$d/gw.log"
  mv "$d/gw.gff.tmp" "$d/gw.gff"
  $PY "$A/02_regions.py" "$DL/genomes/$acc.fna.gz" "$d/gw.gff" "$d/region.fa" "$d/region.tsv"
  "$BIN/miniprot" -t2 --gff -k 5 -n 1 -N 20 -p 0.05 --outs=0.05 --outc=0.05 "$d/region.fa" "$OUT/queries.faa" > "$d/region.gff" 2> "$d/region.log"
done < "$A/genomes.tsv"
(cd "$A" && $PY 03_locus.py)
# BLASTP of human ANGPTL3 against each RefSeq annotation
awk 'BEGIN{p=0} /^>/{p=($1==">ANGPTL3_h")} p' "$OUT/queries.faa" > "$BL/angptl3_h.faa"
for acc in GCF_001466805.2 GCF_014176215.1 GCF_000325575.1; do
  zcat "$DL/refseq/${acc}_protein.faa.gz" > "$BL/$acc.faa"
  "$BIN/makeblastdb" -in "$BL/$acc.faa" -dbtype prot -out "$BL/$acc" > /dev/null
  "$BIN/blastp" -query "$BL/angptl3_h.faa" -db "$BL/$acc" -evalue 1e-10 -max_target_seqs 10 -num_threads 4 \
    -outfmt "6 qseqid sseqid pident length qstart qend qlen sstart send slen evalue bitscore stitle" > "$BL/$acc.angptl3.tsv"
done
(cd "$A" && $PY 04_refseq.py)
echo "done $(date +%T)"
