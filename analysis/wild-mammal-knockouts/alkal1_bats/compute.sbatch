#!/bin/bash
#SBATCH --job-name=bb_wmk_alkal1_bats_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_wmk_alkal1_bats_compute_%j.log
# The compute steps of analysis/wild-mammal-knockouts/alkal1_bats, submitted from the repository root by run_all.sh (sbatch --wait):
#   01_toga.py      TOGA calls for 681 assemblies, the high-quality placental set, and the genome-wide ranking
#   02_lesions.py   TOGA inactivating mutations of ALKAL1 in bats
#   miniprot        the six human query proteins aligned to each of the 18 genomes (one genome at a time, 8 threads)
#   03_slot.py      the ALKAL1 slot between ST18 and RB1CC1 in each genome, and the gap bases in it
#   04_tblastn.py   tblastn of human ALKAL1 and ALKAL2 against each slot (BLAST+ on PATH or in BLAST_BIN)
#   04b_gnomad.py   the gnomAD v4.1 constraint row and variants of ALKAL1, written to results/
# About 20 minutes in all; peak memory about 27 GB (miniprot on the human genome).
set -euo pipefail
A=analysis/wild-mammal-knockouts/alkal1_bats
DATA="${BB_DATA:-data}"
DL="$DATA/wild-mammal-knockouts/alkal1_bats/dl"
OUT="$DATA/wild-mammal-knockouts/alkal1_bats/miniprot"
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
(cd "$A" && $PY 03_slot.py && $PY 04_tblastn.py && $PY 04b_gnomad.py)
echo "done $(date +%T)"
