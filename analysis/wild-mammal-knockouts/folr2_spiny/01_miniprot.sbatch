#!/bin/bash
#SBATCH --job-name=bb_wmk_folr2_spiny_miniprot
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/wild-mammal-knockouts/folr2_spiny/01_miniprot.sbatch
# Aligns the query proteins to each of the 15 genomes with miniprot 0.18 (about 1 minute and 20 GB per genome).
# The maximum intron is set to 10 kb (-G), above the longest intron of FOLR2, ITGAX, and SELP in mouse, rat, and
# gerbil, so that an alignment cannot jump from one gene into its neighbor (ITGAX lies beside ITGAD and ITGAM).
# Set MINIPROT to the miniprot binary if it is not on PATH.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
A=analysis/wild-mammal-knockouts/folr2_spiny
D="${BB_DATA:-data}/wild-mammal-knockouts/folr2_spiny"
MP="${MINIPROT:-miniprot}"
"$MP" --version
${BB_PYTHON:-python3} $A/00_queries.py
mkdir -p "$D/miniprot"
grep -v '^#' $A/assemblies.tsv | cut -f1 | while read -r label; do
  [ -n "$label" ] || continue
  g="$D/dl/genomes/$label.fna.gz"
  [ -s "$g" ] || { echo "missing genome $g" >&2; exit 1; }
  echo "$(date +%T) $label"
  "$MP" -t 16 -j 2 -G 10000 -N 50 -p 0.3 --outs=0.3 --outc=0.2 --gff --aln --trans "$g" "$D/queries.faa" > "$D/miniprot/$label.out.tmp"
  mv "$D/miniprot/$label.out.tmp" "$D/miniprot/$label.out"
done
echo "$(date +%T) done"
