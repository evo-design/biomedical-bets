#!/bin/bash
#SBATCH --job-name=bb_wmk_apoc3_leafnosed_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=03:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_wmk_apoc3_leafnosed_compute_%j.log
# The compute steps of analysis/wild-mammal-knockouts/apoc3_leafnosed, submitted from the repository root by run_all.sh (sbatch --wait):
#   01_toga.py      TOGA calls for APOC3 and APOA1 in 64 bat assemblies, and the APOC3 mutations
#   miniprot        the nine query proteins aligned to each of the 13 genomes (genome-wide, 8 threads)
#   02_regions.py   the apolipoprotein cluster (APOA4 alignment +/- 80 kb) cut from each genome, then aligned again
#                   with relaxed settings
#   03_apoc3.py     APOC3 codon 19, its splice donor, and the APOA1 control in each genome
# About 11 minutes in all (10 to 12 minutes in three runs); peak memory about 20 GB (miniprot indexing a bat genome).
set -euo pipefail
A=analysis/wild-mammal-knockouts/apoc3_leafnosed
DATA="${BB_DATA:-data}"
DL="$DATA/wild-mammal-knockouts/apoc3_leafnosed/dl"
OUT="$DATA/wild-mammal-knockouts/apoc3_leafnosed/miniprot"
MINIPROT="${MINIPROT:-miniprot}"
PY="${BB_PYTHON:-python3}"
mkdir -p "$OUT"
(cd "$A" && $PY 01_toga.py)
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
(cd "$A" && $PY 03_apoc3.py)
echo "done $(date +%T)"
