#!/usr/bin/env bash
# Download every public input used by analysis/loxl4-mash-mice.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/loxl4-mash-mice/dl
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads
# nothing. All inputs are public and served without a login (about 700 MB in total, most of it the two single-cell
# archives).
#
#   bash analysis/loxl4-mash-mice/fetch_data.sh
#
# Sources
#   NCBI GEO, human MASH/NAFLD liver cohorts (bulk RNA-seq or microarray)
#     NCBI-generated raw counts (GRCh38.p13) for GSE135251, GSE126848, GSE130970, GSE167523, GSE162694, with the
#     NCBI gene annotation table; series matrices (sample labels; expression values for the arrays GSE48452 and
#     GSE49541); platform annotations GPL11532 and GPL570; author files for GSE193066 (GCT) and GSE213621 (FPKM)
#   NCBI GEO, mouse MASH and fibrosis models (author supplementary files)
#     GSE301751 and GSE310507 (GAN diet), GSE120977 (CDAHFD), GSE156918 (MCD), GSE275176 (HFHS, CC042 strain),
#     GSE99010 (Western diet and CCl4), GSE119340 (diet NASH)
#   BioStudies S-BSST1361 (Vacca et al. 2024): DESeq2 results of mouse MASLD models, Mouse_DEGs.csv
#   MGI HOM_MouseHumanSequence.rpt: mouse-human orthology (copy retrieved on December 26, 2026; MGI updates it)
#   NCBI GEO single-cell: GSE136103 (human liver, healthy and cirrhotic, CD45- and CD45+ fractions) and GSE129516
#     (mouse liver non-parenchymal cells, chow and NASH diet)
set -euo pipefail
DL="${BB_DATA:-data}/loxl4-mash-mice/dl"
mkdir -p "$DL/geo" "$DL/mouse" "$DL/vacca" "$DL/sc"

get() {  # get <destination> <url>
  local dest="$1" url="$2"
  if [ -s "$dest" ]; then return 0; fi
  echo "fetch: $url"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo
dir() { local g="$1"; echo "${g:0:${#g}-3}nnn/$g"; }

# ---- human cohorts
get "$DL/geo/Human.GRCh38.p13.annot.tsv.gz" "$GEO/rnaseq_counts/annot/Human.GRCh38.p13.annot.tsv.gz"
for g in GSE135251 GSE126848 GSE130970 GSE167523 GSE162694; do
  get "$DL/geo/${g}_raw_counts_NCBI.tsv.gz" "$GEO/rnaseq_counts/${g:0:${#g}-3}nnn/${g}_raw_counts_GRCh38.p13_NCBI.tsv.gz"
done
for g in GSE135251 GSE126848 GSE130970 GSE167523 GSE162694 GSE48452 GSE193066 GSE213621 GSE49541; do
  get "$DL/geo/${g}_series_matrix.txt.gz" "$GEO/series/$(dir $g)/matrix/${g}_series_matrix.txt.gz"
done
get "$DL/geo/GPL11532.annot.gz" "$GEO/platforms/GPL11nnn/GPL11532/annot/GPL11532.annot.gz"
get "$DL/geo/GPL570.annot.gz"   "$GEO/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"
get "$DL/geo/GSE193066_NAFLD.HUn164.gct.gz"     "$GEO/series/$(dir GSE193066)/suppl/GSE193066_NAFLD.HUn164.gct.gz"
get "$DL/geo/GSE213621_FPKMs_allsamples.txt.gz" "$GEO/series/$(dir GSE213621)/suppl/GSE213621_FPKMs_allsamples.txt.gz"

# ---- mouse models
for f in GSE301751_counts.txt.gz GSE310507_counts.txt.gz GSE120977_Gene-fpkm-table.txt.gz \
         GSE156918_raw_gene_counts_matrix.txt.gz GSE275176_tRNAseq_CC042_M-F_20-40-60wks_gene-counts.txt.gz \
         GSE99010_normalized_expression.txt.gz GSE119340_DESeq2_NASH_RNA_seq.csv.gz; do
  g="${f%%_*}"
  get "$DL/mouse/$f" "$GEO/series/$(dir $g)/suppl/$f"
done
for g in GSE301751 GSE310507; do
  get "$DL/mouse/${g}_series_matrix.txt.gz" "$GEO/series/$(dir $g)/matrix/${g}_series_matrix.txt.gz"
done
get "$DL/mouse/HOM_MouseHumanSequence.rpt" "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt"
get "$DL/vacca/Mouse_DEGs.csv" "https://ftp.ebi.ac.uk/biostudies/fire/S-BSST/361/S-BSST1361/Files/Mouse_DEGs.csv"

# ---- single-cell archives
get "$DL/sc/GSE136103_RAW.tar" "$GEO/series/$(dir GSE136103)/suppl/GSE136103_RAW.tar"
get "$DL/sc/GSE129516_RAW.tar" "$GEO/series/$(dir GSE129516)/suppl/GSE129516_RAW.tar"
echo "fetch_data.sh: done"
