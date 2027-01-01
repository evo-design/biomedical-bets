#!/bin/bash
# Heavy steps of analysis/mammal-carried-missense: proteome collapse, gene-set rebuild and check, DIAMOND reciprocal best
# hits, ortholog alignment, allele tables, SpliceAI, and the AlphaMissense lookup. Submitted by run_all.sh from the repository root (sbatch --wait).
#SBATCH --job-name=bb_mammal-carried-missense_compute
#SBATCH --partition=cpu,cpu_preemptible
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --time=4:00:00
#SBATCH --requeue
#SBATCH --output=data/logs/bb_mammal-carried-missense_compute.%j.out
set -euo pipefail
PY="${BB_PYTHON:-python3}"
A=analysis/mammal-carried-missense
DATA="${BB_DATA:-data}/mammal-carried-missense"
T="${SLURM_CPUS_PER_TASK:-8}"
echo "start $(date)"
if [ ! -s $DATA/work/proteomes/HUMAN_MANE.faa ]; then $PY $A/01_prep_proteomes.py $(( T < 32 ? T : 32 )); fi
echo "proteomes done $(date)"
$PY $A/01b_gene_set.py
echo "gene set checked $(date)"
bash $A/02_diamond_rbh.sh $T
if [ ! -s $DATA/work/aln/gene_set_alignments.tsv.gz ]; then $PY $A/03_align_orthologs.py $T; fi
echo "alignments done $(date)"
$PY $A/04_alleles.py
$PY $A/05_spliceai_prep.py 16
bash $A/06_spliceai.sh
echo "spliceai done $(date)"
$PY $A/07_alphamissense.py
echo "end $(date)"
