#!/bin/bash
#SBATCH --job-name=bb_bat-azurocidin-loss_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_bat-azurocidin-loss_compute_%j.log
# The compute steps of analysis/bat-azurocidin-loss, submitted from the repository root by run_all.sh (sbatch --wait):
#   01_toga.py      TOGA calls for 681 assemblies, the high-quality placental set, and the genome-wide ranking
#   miniprot        the five human query proteins aligned to each of the 32 genomes (one genome at a time, 8 threads)
#   03_locus.py     AZU1 calls per genome, and tblastn of the query proteins against the PLPPR3 to PRTN3 interval
# About 45 minutes in all; peak memory about 20 GB (miniprot on the largest genomes).
set -euo pipefail
A=analysis/bat-azurocidin-loss
DATA="${BB_DATA:-data}"
DL="$DATA/bat-azurocidin-loss/dl"
OUT="$DATA/bat-azurocidin-loss/miniprot"
MINIPROT="${MINIPROT:-miniprot}"
PY="${BB_PYTHON:-python3}"
mkdir -p "$OUT"
(cd "$A" && $PY 01_toga.py > /dev/null)
# query panel in queries.tsv order
: > "$OUT/queries.faa"
while IFS=$'\t' read -r label acc gene note; do
  case "$label" in "#"*|"") continue ;; esac
  cat "$DL/uniprot/$acc.fasta" >> "$OUT/queries.faa"
done < "$A/queries.tsv"
"$MINIPROT" --version
while IFS=$'\t' read -r label group family acc dir; do
  case "$label" in "#"*|"") continue ;; esac
  echo "miniprot $label $(date +%T)"
  "$MINIPROT" -t8 -j2 -p 0.2 -N 20 --outn=20 --outs=0.2 --outc=0.1 --gff -P "$label" \
    "$DL/genomes/$label.fna.gz" "$OUT/queries.faa" > "$OUT/$label.gff.tmp"
  mv "$OUT/$label.gff.tmp" "$OUT/$label.gff"
done < "$A/genomes.tsv"
(cd "$A" && $PY 03_locus.py)
echo "done $(date +%T)"
