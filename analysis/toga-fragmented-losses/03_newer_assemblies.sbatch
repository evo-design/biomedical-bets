#!/bin/bash
#SBATCH --job-name=bb_toga-fragmented-losses_miniprot
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=4:00:00
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --output=data/logs/bb_toga-fragmented-losses_miniprot_%j.out
# Align the query proteins of each newer assembly (02_newer_prep.py) with miniprot, two targets at a time.
# Submitted from the repository root by run_all.sh. BB_MINIPROT names the miniprot binary (default: miniprot on PATH).
set -euo pipefail
DL="${BB_DATA:-data}/toga-fragmented-losses"
MP="${BB_MINIPROT:-miniprot}"
"$MP" --version
run_one() {
  local target="$1" base="$2" mp="$3" dl="$4"
  "$mp" -t 16 --gff --outn=3 -I "$dl/genomes/${base}_genomic.fna.gz" "$dl/newer/$target.query.faa" \
    > "$dl/newer/$target.miniprot.gff.tmp" 2> "$dl/newer/$target.miniprot.log"
  local n
  n=$(grep -c '^##PAF' "$dl/newer/$target.miniprot.gff.tmp" || true)
  if [ "$n" -eq 0 ]; then echo "ERROR: no alignments for $target" >&2; return 1; fi
  mv "$dl/newer/$target.miniprot.gff.tmp" "$dl/newer/$target.miniprot.gff"
  echo "$target: $n alignments"
}
export -f run_one
tail -n +2 analysis/toga-fragmented-losses/newer_assemblies.tsv | cut -f1,2 | \
  xargs -P 2 -L 1 bash -c 'run_one "$0" "$1" "'"$MP"'" "'"$DL"'"'
