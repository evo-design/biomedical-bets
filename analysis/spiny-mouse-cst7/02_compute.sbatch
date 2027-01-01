#!/bin/bash
#SBATCH --job-name=bb_spiny-mouse-cst7_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_spiny-mouse-cst7_compute_%j.log
# The compute steps of analysis/spiny-mouse-cst7, submitted from the repository root by run_all.sh (sbatch --wait):
#   01_toga.py     TOGA CST7 copy counts in 53 Muroidea assemblies, and genes with the same Acomys-only pattern
#   miniprot       the six mouse query proteins aligned to each of the 17 genomes (one genome at a time, 8 threads)
#   03_loci.py     CST7 copies in each genome, their neighboring genes, and the Acss1 to Mapre1 junction
#   04_refseq.py   the two RefSeq CST7 models of A. russatus and A. minous
# About 30 minutes in all.
set -euo pipefail
A=analysis/spiny-mouse-cst7
DATA="${BB_DATA:-data}"
DL="$DATA/spiny-mouse-cst7/dl"
OUT="$DATA/spiny-mouse-cst7/miniprot"
MINIPROT="${MINIPROT:-miniprot}"   # set MINIPROT to the miniprot 0.18 binary if it is not on PATH
PY="${BB_PYTHON:-python3}"
mkdir -p "$OUT"
(cd "$A" && $PY 01_toga.py > /dev/null)
: > "$OUT/queries.faa"
while IFS=$'\t' read -r label acc gene note; do
  case "$label" in "#"*|"") continue ;; esac
  cat "$DL/uniprot/$acc.fasta" >> "$OUT/queries.faa"
done < "$A/queries.tsv"
"$MINIPROT" --version
while IFS=$'\t' read -r label species group acc name note; do
  case "$label" in "#"*|"") continue ;; esac
  echo "miniprot $label $(date +%T)"
  "$MINIPROT" -t8 -j2 -p 0.3 -N 50 --outs=0.3 --outc=0.2 --gff -P "$label" \
    "$DL/genomes/$label.fna.gz" "$OUT/queries.faa" > "$OUT/$label.gff.tmp"
  mv "$OUT/$label.gff.tmp" "$OUT/$label.gff"
done < "$A/assemblies.tsv"
(cd "$A" && $PY 03_loci.py && $PY 04_refseq.py)
echo "done $(date +%T)"
