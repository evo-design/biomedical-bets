#!/usr/bin/env bash
# Download every public input used by analysis/jnk3-ipf-fibroblasts.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/jnk3-ipf-fibroblasts/dl
# Run from the repository root. Files that already exist and are non-empty are kept, so a second run downloads
# nothing. All inputs are public and served without a login (about 22.4 GB, almost all of it the Human Lung Cell
# Atlas file).
#
#   bash analysis/jnk3-ipf-fibroblasts/fetch_data.sh
#
# Sources
#   CELLxGENE Census 2023-12-15 source h5ads (exact dataset versions analyzed)
#     9f222629  Human Lung Cell Atlas (HLCA) full, core and extension, raw counts (Sikkema et al. 2023)
#     0fb7916e  Tabula Muris Senis lung, 10x 3' (droplet)
#     05e6f6e3  Tabula Muris Senis lung, Smart-seq2 (FACS)
#     9bb9596d  mouse primary motor cortex CGE-derived interneurons, 10x 3' v2 (detection control for Mapk10)
#     Local copies: if CXG_SNAPSHOT points to a directory of CELLxGENE h5ads named <dataset_id>.h5ad, those files
#     are linked instead of downloaded (our cluster holds a copy of the Census 2023-12-15 source files at
#     /common_datasets/external/references/cellxgene, used by default when it exists). Our copy of the three mouse
#     files has exactly the byte count of the public file; our HLCA copy is 96,090 bytes smaller than the public
#     file, and we have not checked whether the counts differ.
#   NCBI GEO, human IPF and control lung bulk expression
#     GSE134692 (RNA-seq; author raw counts, gene annotation, design), GSE53845 (Agilent GPL6480) and GSE110147
#     (Affymetrix GPL6244) series matrices, with the GPL6480 and GPL6244 annotation files
#   NCBI GEO, Tsukui et al. 2020 GSE132771: Col1a1-GFP+ sorted mouse lung cells, bleomycin-treated and untreated
#     (10x matrices of GSM3891612, GSM3891613, GSM3891616, GSM3891617)
set -euo pipefail
DL="${BB_DATA:-data}/jnk3-ipf-fibroblasts/dl"
mkdir -p "$DL/cxg" "$DL/geo" "$DL/tsukui"
DEFAULT_CXG=/common_datasets/external/references/cellxgene
if [ -z "${CXG_SNAPSHOT+x}" ] && [ -d "$DEFAULT_CXG" ]; then CXG_SNAPSHOT="$DEFAULT_CXG"; fi
CXG_SNAPSHOT="${CXG_SNAPSHOT:-}"

get() {  # get <destination> <url>
  local dest="$1" url="$2"
  if [ -s "$dest" ]; then return 0; fi
  echo "fetch: $url"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

CENSUS=https://cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com/cell-census/2023-12-15/h5ads
for ds in 9f222629-9e39-47d0-b83f-e08d610c7479 0fb7916e-7a68-4a4c-a441-3ab3989f29a7 \
          05e6f6e3-0473-4b85-9f94-bcc5f1b5e04b 9bb9596d-f23f-4558-912f-d4dc7d52721b; do
  dest="$DL/cxg/$ds.h5ad"
  if [ ! -s "$dest" ] && [ -n "$CXG_SNAPSHOT" ] && [ -s "$CXG_SNAPSHOT/$ds.h5ad" ]; then
    ln -s "$CXG_SNAPSHOT/$ds.h5ad" "$dest"
  fi
  get "$dest" "$CENSUS/$ds.h5ad"
done

GEO=https://ftp.ncbi.nlm.nih.gov/geo
dir() { local g="$1"; echo "${g:0:${#g}-3}nnn/$g"; }
for f in GSE134692_raw_counts.txt.gz GSE134692_gene_annotation.txt.gz GSE134692_design.txt.gz; do
  get "$DL/geo/$f" "$GEO/series/$(dir GSE134692)/suppl/$f"
done
for g in GSE134692 GSE53845 GSE110147; do
  get "$DL/geo/${g}_series_matrix.txt.gz" "$GEO/series/$(dir $g)/matrix/${g}_series_matrix.txt.gz"
done
get "$DL/geo/GPL6480.annot.gz" "$GEO/platforms/GPL6nnn/GPL6480/annot/GPL6480.annot.gz"
get "$DL/geo/GPL6244.annot.gz" "$GEO/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz"

for s in GSM3891612_Bleo1_GFPp GSM3891613_Bleo2_GFPp GSM3891616_UT1_GFPp GSM3891617_UT2_GFPp; do
  gsm="${s%%_*}"
  for f in barcodes.tsv.gz genes.tsv.gz matrix.mtx.gz; do
    get "$DL/tsukui/${s}_$f" "$GEO/samples/GSM3891nnn/$gsm/suppl/${s}_$f"
  done
done
echo "fetch_data.sh: done"
