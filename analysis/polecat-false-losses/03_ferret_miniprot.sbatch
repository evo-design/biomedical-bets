#!/bin/bash
#SBATCH --job-name=bb_polecat-false-losses_miniprot
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=3:00:00
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --output=data/logs/bb_polecat-false-losses_miniprot_%j.out
# Align the query proteins (02_ferret_prep.py) to the domestic ferret assembly GCF_011764305.1 with miniprot.
# Submitted from the repository root by run_all.sh. BB_MINIPROT names the miniprot binary (default: miniprot on PATH).
set -euo pipefail
DL="${BB_DATA:-data}/polecat-false-losses"
MP="${BB_MINIPROT:-miniprot}"
"$MP" --version
"$MP" -t 16 --gff --outn=3 -I "$DL/genomes/GCF_011764305.1_ASM1176430v1.1_genomic.fna.gz" "$DL/ferret/ferret.query.faa" \
  > "$DL/ferret/ferret.miniprot.gff.tmp" 2> "$DL/ferret/ferret.miniprot.log"
n=$(grep -c '^##PAF' "$DL/ferret/ferret.miniprot.gff.tmp" || true)
if [ "$n" -eq 0 ]; then echo "ERROR: no alignments" >&2; exit 1; fi
mv "$DL/ferret/ferret.miniprot.gff.tmp" "$DL/ferret/ferret.miniprot.gff"
echo "ferret: $n alignments"
