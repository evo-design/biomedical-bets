#!/usr/bin/env bash
# Download every public input used by analysis/mash-mouse-acss2-klb.
#
# Destination follows shared/paths.py: DL = ${BB_DATA:-data}/mash-mouse-acss2-klb/dl
# Run from the repository root:
#   bash analysis/mash-mouse-acss2-klb/fetch_data.sh
#
# Files that already exist and are non-empty are kept, so reruns skip downloads.
# All inputs are public from NCBI GEO, NCBI Gene, and MGI (about 215 MB in total).
set -euo pipefail
DL="${BB_DATA:-data}/mash-mouse-acss2-klb/dl"
mkdir -p "$DL/geo" "$DL/mouse" "$DL/annot"

get() {  # get <destination> <url>
  local dest="$1" url="$2"
  if [ -s "$dest" ]; then return 0; fi
  echo "fetch: $url"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

GEO="https://ftp.ncbi.nlm.nih.gov/geo"
dir() { local g="$1"; echo "${g:0:${#g}-3}nnn/$g"; }

# ---- Gene annotation and mouse-human orthology
get "$DL/annot/Homo_sapiens.gene_info.gz" "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
get "$DL/annot/Mus_musculus.gene_info.gz" "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Mus_musculus.gene_info.gz"
get "$DL/annot/MRK_ENSEMBL.rpt" "https://www.informatics.jax.org/downloads/reports/MRK_ENSEMBL.rpt"
get "$DL/annot/HOM_MouseHumanSequence.rpt" "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt"
get "$DL/geo/GPL11532.annot.gz" "$GEO/platforms/GPL11nnn/GPL11532/annot/GPL11532.annot.gz"

# NCBI Gene and MGI replace these four files in place. The analysis used the copies downloaded on December 27, 2026
# (MGI release of December 21, 2026). A newer copy can change symbol mapping and the ortholog count, so a mismatch is
# reported as a warning; set STRICT_ANNOT=1 to stop instead.
check_md5() {  # check_md5 <file> <md5>
  local got
  got=$(md5sum < "$1" | cut -d' ' -f1)
  if [ "$got" != "$2" ]; then
    echo "WARNING: $1 differs from the December 27, 2026 copy used for the published numbers (md5 $got, expected $2)" >&2
    if [ "${STRICT_ANNOT:-0}" = "1" ]; then exit 1; fi
  fi
}
check_md5 "$DL/annot/Homo_sapiens.gene_info.gz" 549c1dee6f940f4f9bd472272d45edc8
check_md5 "$DL/annot/Mus_musculus.gene_info.gz" 5be2240fc12282cf22a7a3ee8c04d6af
check_md5 "$DL/annot/MRK_ENSEMBL.rpt" 4959e6be71a5b584da63c2adc951d5fa
check_md5 "$DL/annot/HOM_MouseHumanSequence.rpt" 9b6a05f6476d465cae604e35ef98cfe9

# ---- Human MASH/MASLD cohorts (6 discovery + 2 independent validation)
for g in GSE135251 GSE126848 GSE48452 GSE167523 GSE130970 GSE193066 GSE162694 GSE213621; do
  get "$DL/geo/${g}_series_matrix.txt.gz" "$GEO/series/$(dir $g)/matrix/${g}_series_matrix.txt.gz"
done
get "$DL/geo/GSE135251_RAW.tar" "$GEO/series/$(dir GSE135251)/suppl/GSE135251_RAW.tar"
get "$DL/geo/GSE126848_Gene_counts_raw.txt.gz" "$GEO/series/$(dir GSE126848)/suppl/GSE126848_Gene_counts_raw.txt.gz"
get "$DL/geo/GSE167523_Raw_gene_counts_matrix.txt.gz" "$GEO/series/$(dir GSE167523)/suppl/GSE167523_Raw_gene_counts_matrix.txt.gz"
get "$DL/geo/GSE167523_Sample_phenotype_correspondence.xlsx" "$GEO/series/$(dir GSE167523)/suppl/GSE167523_Sample_phenotype_correspondence.xlsx"
get "$DL/geo/GSE130970_all_sample_salmon_tximport_counts_entrez_gene_ID.csv.gz" "$GEO/series/$(dir GSE130970)/suppl/GSE130970_all_sample_salmon_tximport_counts_entrez_gene_ID.csv.gz"
get "$DL/geo/GSE193066_NAFLD.HUn106.gct.gz" "$GEO/series/$(dir GSE193066)/suppl/GSE193066_NAFLD.HUn106.gct.gz"
get "$DL/geo/GSE162694_raw_counts.csv.gz" "$GEO/series/$(dir GSE162694)/suppl/GSE162694_raw_counts.csv.gz"
get "$DL/geo/GSE213621_FPKMs_allsamples.txt.gz" "$GEO/series/$(dir GSE213621)/suppl/GSE213621_FPKMs_allsamples.txt.gz"

# ---- Mouse MASH models (7 discovery + 3 extra datasets = 10 mouse MASH datasets) and 1 diet-composition control
for g in GSE301751 GSE310507 GSE256063 GSE316023; do
  get "$DL/mouse/${g}_series_matrix.txt.gz" "$GEO/series/$(dir $g)/matrix/${g}_series_matrix.txt.gz"
done
for f in GSE301751_counts.txt.gz GSE310507_counts.txt.gz GSE119340_DESeq2_NASH_RNA_seq.csv.gz \
         GSE120977_Gene-fpkm-table.txt.gz GSE156918_raw_gene_counts_matrix.txt.gz \
         GSE275176_tRNAseq_CC042_M-F_20-40-60wks_gene-counts.txt.gz GSE99010_normalized_expression.txt.gz \
         GSE256063_gene_counts_matrix.txt.gz GSE316023_COUNT_NCOMMS-25-40823-T.csv.gz \
         GSE110710_processed-raw-fpkm.xlsx; do
  g="${f%%_*}"
  get "$DL/mouse/$f" "$GEO/series/$(dir $g)/suppl/$f"
done
echo "fetch_data.sh: done"
