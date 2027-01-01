#!/bin/bash
#SBATCH --job-name=bb_wmk_ubd_spiny_search
# The partition is specific to our cluster; change or drop it elsewhere.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=12
#SBATCH --mem=80G
#SBATCH --time=04:00:00
#SBATCH --output=data/logs/%x_%j.log
# Submit from the repository root: sbatch --wait analysis/wild-mammal-knockouts/ubd_spiny/01_search.sbatch
# Runs 01_genome.sh on the 15 genomes of assemblies.tsv, three at a time with 4 threads each (about 10 minutes),
# then 04_toga.py, which reads the TOGA tables of every mammal assembly with 8 threads.
# Without SLURM, run it with bash from the repository root (SLURM_SUBMIT_DIR defaults to the current folder).
# Tools: miniprot 0.18 (MINIPROT), BLAST+ 2.x (BLAST_BIN, the folder holding makeblastdb, tblastn, and blastn),
# samtools (SAMTOOLS); each defaults to the program on PATH.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
A=analysis/wild-mammal-knockouts/ubd_spiny
D="${BB_DATA:-data}/wild-mammal-knockouts/ubd_spiny"
"${MINIPROT:-miniprot}" --version
"${BLAST_BIN:+$BLAST_BIN/}blastn" -version | head -1
# query proteins: FAT10 (mouse, human) and mouse Gabbr1 for miniprot; FAT10 alone for tblastn
: > "$D/queries.faa"
while IFS=$'\t' read -r label acc gene species; do
  case "$label" in "#"*|"") continue ;; esac
  sed "1s/^>.*/>$label/" "$D/dl/uniprot/$acc.fasta" >> "$D/queries.faa"
done < "$A/queries.tsv"
awk '/^>/{keep = ($1 == ">m_Ubd" || $1 == ">h_UBD")} keep' "$D/queries.faa" > "$D/ubd.faa"
grep -v '^#' "$A/assemblies.tsv" | cut -f1 | grep -v '^$' \
  | xargs -P 3 -I{} bash "$A/01_genome.sh" {} 4
rm -rf "$D/scratch"
echo "$(date +%T) all genomes done"
# TOGA UBD calls for 681 mammal assemblies (reads about 5 GB of tables, 8 threads, a few minutes)
(cd "$A" && TOGA_THREADS=8 "${BB_PYTHON:-python3}" 04_toga.py > /dev/null)
echo "$(date +%T) TOGA done"
