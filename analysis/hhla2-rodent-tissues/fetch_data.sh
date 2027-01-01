#!/usr/bin/env bash
# Download the public inputs of the hhla2-rodent-tissues analysis and align the two guinea-pig read sets.
# Run from the repository root:  bash analysis/hhla2-rodent-tissues/fetch_data.sh
# Files land under ${BB_DATA:-data}/hhla2-rodent-tissues/. Existing files are kept, so a second run downloads nothing.
#   geo/   Bens et al. 2018 count tables (GEO GSE98653 guinea pig, GSE98663 naked mole-rat, GSE98667 naked mole-rat
#          liver), NCBI GEO supplementary files
#   lu/    Lu et al. 2022 per-sample salmon tables (GEO GSE190756; naked mole-rat and guinea-pig tissues)
#   hpa/   Human Protein Atlas release 26 consensus tissue RNA (rna_tissue_consensus.tsv.zip)
#   ref/   guinea-pig RefSeq genome and annotation GCF_034190915.1 (mCavPor4.1), checked against NCBI's md5 list, and a
#          five-transcript RefSeq mRNA panel (Hhla2 XM_091468421.1, Tmigd2 XM_091498340.1, Alb XM_005002671.4,
#          Snap25 XM_013159939.4, Actb XM_005003653.5) from NCBI E-utilities
#   ena/   ENA run reports (read counts) for GSE43013 (BioProject PRJNA184055) and PRJNA580502
#   align/ reads of the two guinea-pig cohorts that reach the five genes, written by align.sbatch (about 1 hour on 32
#          cores, through SLURM with sbatch --wait; the raw reads are streamed from SRA and not kept). Skipped when
#          align/DONE exists.
# Files were downloaded on December 27, 2026.
set -euo pipefail
A=analysis/hhla2-rodent-tissues
D="${BB_DATA:-data}/hhla2-rodent-tissues"
mkdir -p "$D"/{geo,lu,hpa,ref,ena,align} data/logs

get() {  # get <url> <destination>
  if [ -s "$2" ]; then echo "have $2"; return 0; fi
  echo "get  $1"
  curl -fsSL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo
get $GEO/series/GSE98nnn/GSE98653/suppl/GSE98653_GP_counts.xls.gz "$D/geo/GSE98653_GP_counts.xls.gz"
get $GEO/series/GSE98nnn/GSE98663/suppl/GSE98663_NMR_counts.xls.gz "$D/geo/GSE98663_NMR_counts.xls.gz"
get $GEO/series/GSE98nnn/GSE98667/suppl/GSE98667_NMR_count.xls.gz "$D/geo/GSE98667_NMR_count.xls.gz"
while read -r f; do
  gsm=${f%%_*}
  get "$GEO/samples/${gsm:0:7}nnn/$gsm/suppl/$f" "$D/lu/$f"
done < $A/lu_files.txt

get https://v26.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip "$D/hpa/rna_tissue_consensus.tsv.zip"

NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/034/190/915/GCF_034190915.1_mCavPor4.1
get $NCBI/md5checksums.txt "$D/ref/md5checksums.txt"
for f in GCF_034190915.1_mCavPor4.1_genomic.fna.gz GCF_034190915.1_mCavPor4.1_genomic.gff.gz; do
  get "$NCBI/$f" "$D/ref/$f"
  want=$(awk -v f="./$f" '$2==f{print $1}' "$D/ref/md5checksums.txt")
  have=$(md5sum "$D/ref/$f" | cut -d' ' -f1)
  [ -n "$want" ] && [ "$want" = "$have" ] || { echo "md5 mismatch for $f ($have vs $want)" >&2; exit 1; }
done
if [ ! -s "$D/ref/panel.fa" ]; then
  curl -fsSL --retry 5 "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=XM_091468421.1,XM_091498340.1,XM_005002671.4,XM_013159939.4,XM_005003653.5&rettype=fasta&retmode=text" \
    | awk '/^>/{split($0,a,"(");split(a[2],b,")");print ">" toupper(b[1]); next}{print}' > "$D/ref/panel.fa.part"
  [ "$(grep -c '^>' "$D/ref/panel.fa.part")" = 5 ] || { echo "panel download incomplete" >&2; exit 1; }
  mv "$D/ref/panel.fa.part" "$D/ref/panel.fa"
fi

ENA="https://www.ebi.ac.uk/ena/portal/api/filereport?result=read_run&fields=run_accession,sample_alias,scientific_name,read_count,library_layout&format=tsv"
get "$ENA&accession=PRJNA184055" "$D/ena/PRJNA184055.tsv"
get "$ENA&accession=PRJNA580502" "$D/ena/PRJNA580502.tsv"

if [ ! -e "$D/align/DONE" ]; then
  sbatch --wait $A/align.sbatch > /dev/null
fi
[ -e "$D/align/DONE" ] || { echo "alignment step did not finish" >&2; exit 1; }
echo "fetch_data.sh done"
