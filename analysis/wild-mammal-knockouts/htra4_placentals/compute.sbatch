#!/bin/bash
#SBATCH --job-name=bb_wmk_htra4_placentals_compute
# The partition names are specific to our cluster; change them for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_wmk_htra4_placentals_compute_%j.log
# The compute steps of analysis/wild-mammal-knockouts/htra4_placentals, submitted from the repository root by run_all.sh (sbatch --wait):
#   01_toga.py      TOGA HTRA4 calls for 681 assemblies, by clade and species
#   02_lesions.py   TOGA inactivating mutations of HTRA4 and their sharing within and between clades
#   miniprot        the seven human query proteins aligned to each of the 25 genomes (one genome at a time, 8 threads)
#   03_slot.py      the HTRA4 alignment at the PLEKHA2-TM2D2 slot in each genome, with frameshifts and stops
#   04_context.py   HPA expression, gnomAD constraint, and the RefSeq orangutan model
# About an hour in all; peak memory about 20 GB (miniprot on a 3 Gb genome). MINIPROT points at the miniprot binary
# (default: miniprot on PATH; version 0.18 was used).
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
A=analysis/wild-mammal-knockouts/htra4_placentals
DATA="${BB_DATA:-data}"
DL="$DATA/wild-mammal-knockouts/htra4_placentals/dl"
OUT="$DATA/wild-mammal-knockouts/htra4_placentals/miniprot"
MINIPROT="${MINIPROT:-miniprot}"
PY="${BB_PYTHON:-python3}"
mkdir -p "$OUT"
(cd "$A" && $PY 01_toga.py > /dev/null && $PY 02_lesions.py)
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
(cd "$A" && $PY 03_slot.py && $PY 04_context.py)
echo "compute.sbatch: done $(date +%T)"
