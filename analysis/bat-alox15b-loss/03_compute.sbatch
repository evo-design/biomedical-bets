#!/bin/bash
#SBATCH --job-name=bb_bat-alox15b-loss_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_bat-alox15b-loss_compute_%j.log
# The compute steps of analysis/bat-alox15b-loss, submitted from the repository root by run_all.sh (sbatch --wait):
#   01_toga.py      TOGA calls for 681 assemblies, the high-quality placental set, and the genome-wide ranking
#   02_lesions.py   TOGA inactivating mutations of ALOX15B in bats
#   miniprot        the eight human query proteins aligned to each of the 17 genomes (one genome at a time, 8 threads)
#   04_slot.py      the ALOX15B slot between GUCY2D and ALOX12B in each genome, and the gap bases in it
# About 45 minutes in all; peak memory about 20 GB (miniprot on the human genome).
set -euo pipefail
A=analysis/bat-alox15b-loss
DATA="${BB_DATA:-data}"
DL="$DATA/bat-alox15b-loss/dl"
OUT="$DATA/bat-alox15b-loss/miniprot"
MINIPROT="${MINIPROT:-miniprot}"
PY="${BB_PYTHON:-python3}"
mkdir -p "$OUT"
(cd "$A" && $PY 01_toga.py > /dev/null && $PY 02_lesions.py)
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
  "$MINIPROT" -t8 -j2 -N 10 -p 0.3 --outs=0.3 --gff -P "$label" "$DL/genomes/$label.fna.gz" "$OUT/queries.faa" > "$OUT/$label.gff.tmp"
  mv "$OUT/$label.gff.tmp" "$OUT/$label.gff"
done < "$A/genomes.tsv"
(cd "$A" && $PY 04_slot.py)
echo "done $(date +%T)"
