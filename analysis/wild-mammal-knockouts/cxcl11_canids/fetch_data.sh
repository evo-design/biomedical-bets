#!/usr/bin/env bash
# Download the public inputs of the wild-mammal-knockouts/cxcl11_canids analysis. Run from the repository root:
#   bash analysis/wild-mammal-knockouts/cxcl11_canids/fetch_data.sh
# Files land under ${BB_DATA:-data}/wild-mammal-knockouts/cxcl11_canids/. Existing files (or copies placed there earlier) are kept, so a
# second run downloads nothing. All inputs are open access.
#   - genome regions, reference sequences, and the canFam4 locus: 00_fetch_inputs.py (NCBI E-utilities, Ensembl REST,
#     UCSC Genome Browser API)
#   - Dog10K SNP and indel call sets (1,987 canids, canFam4), sample table, and callable-genome mask: remote tabix queries
#     of https://kiddlabshare.med.umich.edu/dog10K/
#   - canine macrophage RNA-seq (BioProject PRJNA856643; SRR20018883 resting M0, SRR20018880 M1-polarized): each run is
#     streamed from the SRA open-data bucket and aligned to the canFam4 locus by rna_align.sbatch (about 1 hour per run
#     through SLURM); only the locus alignments are kept.
# Tools: tabix (htslib); miniprot; and, for the RNA step, fasterq-dump, minimap2, and samtools (set SRA_BIN to their
# directory if they are not on PATH).
set -euo pipefail
A=analysis/wild-mammal-knockouts/cxcl11_canids
DATA="${BB_DATA:-data}"
OWN="$DATA/wild-mammal-knockouts/cxcl11_canids"
PY="${BB_PYTHON:-python3}"
mkdir -p "$OWN"/{ref,regions,dog10k,rna} data/logs

get() {  # get <url> <destination>
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

# --- sequences ---
$PY $A/00_fetch_inputs.py

# --- Dog10K (release SNP_and_indel_calls_2021-10-17; canFam4 coordinates) ---
K="$OWN/dog10k"
B=https://kiddlabshare.med.umich.edu/dog10K
V=$B/SNP_and_indel_calls_2021-10-17
get $V/callset.README.txt "$K/callset.README.txt"
get $B/sample-information/dog10K-alignment-sample-table.2022-02-23-v7.txt "$K/sample_table_v7.txt"
get $B/callable-genome-mask/PASS.bed.gz "$K/PASS.bed.gz"
get $B/callable-genome-mask/callable-genome.README.txt "$K/callable-genome.README.txt"
TABIX="${TABIX:-tabix}"
tq() {  # tq <vcf.gz> <region> <destination> [header]
  if [ -s "$3" ]; then echo "have $3"; return; fi
  if [ "${4:-}" = "header" ]; then (cd "$K" && $TABIX -h "$1" "$2") > "$3.part"
  else (cd "$K" && $TABIX "$1" "$2") > "$3.part"; fi
  mv "$3.part" "$3"; rm -f "$K"/*.tbi
}
# codon 41 is chr32:39558732-39558734 and the start codon chr32:39557845-39557847 (02_dog10k.py checks both)
for f in AutoAndXPAR.SNPs.vqsr99 AutoAndXPAR.nonSNPs.filter; do
  tq $V/$f.vcf.gz chr32:39558702-39558764 "$K/site_$f.vcf" header          # codon 41 +-30 bp, with sample names
  if [ ! -s "$K/gene_$f.tsv" ]; then   # CXCL11 gene span (human NM_005409 aligned to canFam4, UCSC xenoRefGene), site columns only
    (cd "$K" && $TABIX $V/$f.vcf.gz chr32:39557776-39560358) | cut -f1-8 > "$K/gene_$f.tsv.part"
    mv "$K/gene_$f.tsv.part" "$K/gene_$f.tsv"; rm -f "$K"/*.tbi
  fi
done
tq $V/AutoAndXPAR.SNPs.vqsr99.vcf.gz chr32:39558673-39558673 "$K/flankA.vcf" header   # nearest genotyped SNP upstream
tq $V/AutoAndXPAR.SNPs.vqsr99.vcf.gz chr32:39558768-39558768 "$K/flankB.vcf"          # nearest genotyped SNP downstream
tq $V/AutoAndXPAR.SNPs.vqsr99.vcf.gz chr32:39557835-39557857 "$K/start_SNPs.vcf" header

# --- CXCL9 and CXCL10 exons on the canFam4 locus (cat proteins aligned with miniprot) ---
if [ ! -s "$OWN/rna/locus_miniprot.gff" ]; then
  ${MINIPROT:-miniprot} --gff -j1 -N 3 "$OWN/rna/dog_canFam4_cxcl_locus.fa" "$OWN/ref/cat_proteins.faa" > "$OWN/rna/locus_miniprot.gff.part"
  mv "$OWN/rna/locus_miniprot.gff.part" "$OWN/rna/locus_miniprot.gff"
fi

# --- macrophage RNA-seq, aligned to the locus ---
for R in SRR20018883 SRR20018880; do
  if [ -s "$OWN/rna/$R.bam" ] && [ -s "$OWN/rna/$R.nreads" ]; then echo "have $OWN/rna/$R.bam"; continue; fi
  if [ -n "${SLURM_JOB_ID:-}" ]; then bash $A/rna_align.sbatch $R; else sbatch --wait --job-name=bb_wmk_cxcl11_canids_rna_$R $A/rna_align.sbatch $R > /dev/null; fi
done
