#!/bin/bash
#SBATCH --job-name=bb_wmk_f11_bats_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_wmk_f11_bats_compute_%j.log
# The compute steps of analysis/wild-mammal-knockouts/f11_bats, submitted from the repository root by run_all.sh (sbatch --wait):
#   01_toga.py        TOGA calls for F11 and KLKB1 in 64 bat assemblies, F11 mutations, shared lesions, loss events
#   miniprot          the four query proteins aligned to each of the 16 genomes (genome-wide, 8 threads)
#   02_regions.py     the KLKB1 locus +/- 250 kb cut from each genome, then aligned again with relaxed settings
#   03_f11_locus.py   F11 at its syntenic position next to KLKB1 in each genome
#   04_refseq.py      NCBI RefSeq records: F11 and KLKB1 models of the second Egyptian fruit bat assembly, and the
#                     Miniopterus natalensis F11 model
# About 15 minutes in all; peak memory about 29 GB (miniprot indexing a bat genome).
set -euo pipefail
A=analysis/wild-mammal-knockouts/f11_bats
DATA="${BB_DATA:-data}"
DL="$DATA/wild-mammal-knockouts/f11_bats/dl"
OUT="$DATA/wild-mammal-knockouts/f11_bats/miniprot"
MINIPROT="${MINIPROT:-miniprot}"   # set MINIPROT to the miniprot binary if it is not on PATH
PY="${BB_PYTHON:-python3}"
mkdir -p "$OUT"
(cd "$A" && $PY 01_toga.py)
# query panel, relabeled in queries.tsv order
: > "$OUT/queries.faa"
while IFS=$'\t' read -r label src acc note; do
  case "$label" in "#"*|"") continue ;; esac
  echo ">$label" >> "$OUT/queries.faa"
  grep -v '^>' "$DL/queries/$acc.fasta" | tr -d '\n' | fold -w 80 >> "$OUT/queries.faa"
  echo >> "$OUT/queries.faa"
done < "$A/queries.tsv"
"$MINIPROT" --version
while IFS=$'\t' read -r label group family acc dir note; do
  case "$label" in "#"*|"") continue ;; esac
  echo "miniprot $label $(date +%T)"
  d="$OUT/$label"; mkdir -p "$d"
  "$MINIPROT" -t8 --gff -N 10 -p 0.2 --outs=0.2 "$DL/genomes/$acc.fna.gz" "$OUT/queries.faa" > "$d/gw.gff.tmp" 2> "$d/gw.log"
  mv "$d/gw.gff.tmp" "$d/gw.gff"
  $PY "$A/02_regions.py" "$DL/genomes/$acc.fna.gz" "$d/gw.gff" "$d/region.fa" "$d/region.tsv"
  "$MINIPROT" -t2 --gff -k 5 -n 1 -N 20 -p 0.05 --outs=0.05 --outc=0.05 "$d/region.fa" "$OUT/queries.faa" > "$d/region.gff" 2> "$d/region.log"
done < "$A/genomes.tsv"
(cd "$A" && $PY 03_f11_locus.py && $PY 04_refseq.py)
echo "done $(date +%T)"
