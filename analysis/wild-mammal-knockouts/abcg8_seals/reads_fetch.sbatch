#!/bin/bash
# Fetch the read-level inputs in one SLURM job (called by fetch_data.sh when files are missing; submit from the
# repository root): the five liver RNA runs in liver_runs.tsv, filtered to reads that touch the four liver genes, and
# the eight Logan per-run contig sets in logan_runs.tsv, filtered to contigs spanning the ABCG8 codon 163 site. About
# 1 to 2 hours, most of it network transfer (17 GB of SRA files, kept only while each run is read, and 8 GB of contigs).
# Set SRA_BIN to the SRA Toolkit (3.x) directory and ZSTD to a zstd binary if they are not on PATH.
#SBATCH --job-name=bb_wmk_abcg8_seals_reads
# The partition name is specific to our cluster; change it for yours.
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --requeue
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=data/logs/%x_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
A=analysis/wild-mammal-knockouts/abcg8_seals
OWN="${BB_DATA:-data}/wild-mammal-knockouts/abcg8_seals"
mkdir -p "$OWN/liver" "$OWN/logan" "$OWN/tmp"
tail -n +2 "$A/liver_runs.tsv" | awk -F'\t' '{print $1, $7}' | xargs -P 5 -n 2 bash "$A/reads_one.sh" liver &
p1=$!
tail -n +2 "$A/logan_runs.tsv" | cut -f1 | xargs -P 4 -n 1 bash "$A/reads_one.sh" logan &
p2=$!
wait "$p1"
wait "$p2"
echo "reads_fetch: done $(date +%T)"
