#!/usr/bin/env bash
# Download every public input used by analysis/triploid-embryo-alu.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/triploid-embryo-alu/dl
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads
# nothing. About 1.4 GB of downloads (3.2 GB once the genome is unpacked).
#
#   bash analysis/triploid-embryo-alu/fetch_data.sh
#
# Sources
#   GEO GSE101571 (Wu et al. 2018, human preimplantation embryo ATAC-seq; aligned to hg19, replicates pooled)
#     supplementary files: MACS peak calls (*_peaks.bed.gz) and 100-bp RPKM tracks (*_100bp_rpkm.wig.gz) for 2-cell
#     and 8-cell embryos from normally fertilized (2PN) and tripronuclear (3PN) zygotes; series matrices of both
#     sequencing platforms (sample titles)
#     https://ftp.ncbi.nlm.nih.gov/geo/series/GSE101nnn/GSE101571/
#   SRA run table of the same study (SRP112718), for read counts and read lengths per library
#     https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRP112718
#   UCSC hg19 annotation tables: RepeatMasker (rmsk), CpG islands (cpgIslandExt), RefSeq genes (refGene) and
#     GENCODE V19 comprehensive genes (wgEncodeGencodeCompV19); hg19 genome FASTA
#     https://hgdownload.soe.ucsc.edu/goldenPath/hg19/
set -euo pipefail
DL="${BB_DATA:-data}/triploid-embryo-alu/dl"
mkdir -p "$DL"

get() {  # url, output file name
  local url="$1" out="$DL/$2"
  if [ -s "$out" ]; then echo "have $2"; return 0; fi
  echo "downloading $2"
  curl -sS -L --fail --retry 5 --retry-delay 10 -o "$out.part" "$url"
  mv "$out.part" "$out"
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE101nnn/GSE101571
for s in 2cell_2pn 2cell_3pn 8cell_2pn 8cell_3pn; do
  get "$GEO/suppl/GSE101571_${s}_peaks.bed.gz" "GSE101571_${s}_peaks.bed.gz"
  get "$GEO/suppl/GSE101571_${s}_100bp_rpkm.wig.gz" "GSE101571_${s}_100bp_rpkm.wig.gz"
done
for gpl in GPL11154 GPL16791; do
  get "$GEO/matrix/GSE101571-${gpl}_series_matrix.txt.gz" "GSE101571-${gpl}_series_matrix.txt.gz"
done
get "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRP112718" "sra_runinfo_SRP112718.csv"

UCSC=https://hgdownload.soe.ucsc.edu/goldenPath/hg19
for t in rmsk cpgIslandExt refGene wgEncodeGencodeCompV19; do
  get "$UCSC/database/$t.txt.gz" "$t.txt.gz"
done
if [ ! -s "$DL/hg19.fa" ]; then
  get "$UCSC/bigZips/hg19.fa.gz" "hg19.fa.gz"
  gunzip -c "$DL/hg19.fa.gz" > "$DL/hg19.fa.part" && mv "$DL/hg19.fa.part" "$DL/hg19.fa"
  rm -f "$DL/hg19.fa.gz"
fi
echo "fetch_data.sh: done"
