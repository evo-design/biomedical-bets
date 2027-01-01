#!/usr/bin/env bash
# Download every public input used by analysis/readthrough-undercount (except the SRA reads, which 05_align.sh streams).
#
# Destination: DL = ${BB_DATA:-data}/readthrough-undercount/dl. Run from the repository root. Files that already exist
# and are non-empty are skipped. All inputs are open access.
#
#   bash analysis/readthrough-undercount/fetch_data.sh                # download what is missing (about 15 GB)
#   CHECK_ONLY=1 bash analysis/readthrough-undercount/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/readthrough-undercount/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
PUB="${BB_PUBLIC:-$DATA/public}"
FAILED=0

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo
gsm() {  # gsm FILE: GEO sample supplementary file (name starts with the GSM accession)
  local f="$1" g="${1%%_*}"; g="${g%%-*}"
  get "$GEO/samples/${g:0:${#g}-3}nnn/$g/suppl/$f" "$DL/geo/$f"
}

# ---------------------------------------------------------------- the two matrices of the original diagnosis
# GSE161045 (Xu et al. 2023; putamen, 12 donors): per-sample 10x matrices, GENCODE v27 features.
get "$GEO/series/GSE161nnn/GSE161045/suppl/GSE161045_RAW.tar" "$DL/geo/GSE161045_RAW.tar"
# GSE293075 (caudate and putamen of four primates; human part only).
for k in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz metadata.tsv.gz; do
  get "$GEO/series/GSE293nnn/GSE293075/suppl/GSE293075_human_caudate_putamen_$k" "$DL/geo/GSE293075_human_caudate_putamen_$k"
done
# GSE225158 (Phan et al. 2024; caudate and putamen, 22 samples from 12 donors; 10x 2020-A reference): the comparison matrix.
# The analysis reads the decompressed h5ad (8.8 GB).
H=GSE225158_BU_OUD_Striatum_refined_all_SeuratObj_N22.h5ad
if [ "$CHECK_ONLY" = "1" ]; then
  get "$GEO/series/GSE225nnn/GSE225158/suppl/$H.gz" "$DL/geo/$H.gz"
elif [ ! -s "$DL/geo/$H" ]; then
  get "$GEO/series/GSE225nnn/GSE225158/suppl/$H.gz" "$DL/geo/$H.gz"
  gunzip -c "$DL/geo/$H.gz" > "$DL/geo/$H.part" && mv "$DL/geo/$H.part" "$DL/geo/$H"
else
  echo "have $DL/geo/$H"
fi

# ---------------------------------------------------------------- further public striatal matrices
# GSE152058 (Lee et al. 2020, Huntington's disease and control striatum; Cell Ranger 3.1, 10x 3.0.0 pre-mRNA reference)
for k in features_GRCh38.tsv.gz human_snRNA_processed_rowdata.tsv.gz human_snRNA_processed_coldata.tsv.gz human_snRNA_processed_counts.mtx.gz; do
  get "$GEO/series/GSE152nnn/GSE152058/suppl/GSE152058_$k" "$DL/geo/GSE152058_$k"
done
# GSE180928 (Lim et al. 2022; 10x 1.2.0 with DropEst; gene-filtered matrix)
for k in metadata.csv.gz filtered_cell_counts.csv.gz; do
  get "$GEO/series/GSE180nnn/GSE180928/suppl/GSE180928_$k" "$DL/geo/GSE180928_$k"
done
# Three recent series built on readthrough-free references (10x 2020-A or later)
for s in GSM9227466_1c_NAc GSM9227467_2c_NAc; do for k in features.tsv.gz barcodes.tsv.gz matrix.mtx.gz; do gsm "$s-$k"; done; done   # GSE307587
for f in GSM9657487_RS_07_2025_2_raw_feature_bc_matrix.h5 GSM9657491_RS_08_2025_1_raw_feature_bc_matrix.h5 GSM9657507_RS_09_2025_1_raw_feature_bc_matrix.h5; do gsm "$f"; done   # GSE327450
for f in GSM9983202_250307Kel_PT2_83_raw_feature_bc_matrix.h5 GSM9983203_250307Kel_PT2_85_raw_feature_bc_matrix.h5 GSM9983204_250307Kel_PT2_86_raw_feature_bc_matrix.h5; do gsm "$f"; done   # GSE344678
# Tran et al. 2021 nucleus accumbens, as served by CZ CELLxGENE Discover (dataset d7cff847-6403-44a6-ad8a-2f5a783639dd)
get "https://datasets.cellxgene.cziscience.com/d7cff847-6403-44a6-ad8a-2f5a783639dd.h5ad" "$DL/cellxgene/d7cff847-6403-44a6-ad8a-2f5a783639dd.h5ad"

# ---------------------------------------------------------------- annotations and reference feature lists
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_27/gencode.v27.annotation.gtf.gz" "$DL/gencode/gencode.v27.annotation.gtf.gz"
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/gencode.v32.annotation.gtf.gz" "$DL/gencode/gencode.v32.annotation.gtf.gz"
get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV32.txt.gz" "$DL/ucsc/wgEncodeGencodeCompV32.txt.gz"
# UCSC hg38 (shared with other analyses under PUBLIC/hg38; 05_align.sh extracts the primary chromosomes)
if [ "$CHECK_ONLY" = "1" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$PUB/hg38/hg38.fa.gz"
elif [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$PUB/hg38/hg38.fa.gz"
  gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa.part" && mv "$PUB/hg38/hg38.fa.part" "$PUB/hg38/hg38.fa"
else
  echo "have $PUB/hg38/hg38.fa"
fi
# Feature lists of 10x reference builds, read from 10x public example datasets processed with each build:
# GRCh38-1.2.0 (pbmc4k, Cell Ranger 2.1.0), GRCh38-3.0.0 (pbmc_1k_v3), GRCh38-2020-A (Cell Ranger 4.0 and 6.1 examples).
TX=https://cf.10xgenomics.com/samples/cell-exp
get "$TX/2.1.0/pbmc4k/pbmc4k_filtered_gene_bc_matrices.tar.gz" "$DL/tenx/pbmc4k_filtered_gene_bc_matrices.tar.gz"
get "$TX/3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.tar.gz" "$DL/tenx/pbmc_1k_v3_filtered_feature_bc_matrix.tar.gz"
get "$TX/4.0.0/SC3_v3_NextGem_DI_PBMC_10K/SC3_v3_NextGem_DI_PBMC_10K_filtered_feature_bc_matrix.tar.gz" "$DL/tenx/SC3_v3_NextGem_DI_PBMC_10K_filtered_feature_bc_matrix.tar.gz"
get "$TX/6.1.0/10k_PBMC_3p_nextgem_Chromium_X/10k_PBMC_3p_nextgem_Chromium_X_filtered_feature_bc_matrix.tar.gz" "$DL/tenx/10k_PBMC_3p_nextgem_Chromium_X_filtered_feature_bc_matrix.tar.gz"

# The SRA runs (first 30 million spots of each) are streamed by 05_align.sh with fastq-dump:
#   SRR13005783 (GSE161045 CTRL1), SRR13005791 (GSE161045 PD1), SRR32883897 (GSE293075 putamen), SRR32883911 (GSE293075 caudate)

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"; [ "$FAILED" = "0" ]
fi
