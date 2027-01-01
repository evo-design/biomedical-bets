#!/usr/bin/env bash
# Download every public input used by analysis/ltr10f-colonocytes.
#
# Destinations follow shared/paths.py:
#   PUBLIC = ${BB_PUBLIC:-${BB_DATA:-data}/public}       shared resources (hg38 sequence and RepeatMasker, GENCODE v44)
#   DL     = ${BB_DATA:-data}/ltr10f-colonocytes/dl       inputs specific to this bet (one directory per source)
# Run from the repository root. Files that already exist and are non-empty are skipped.
# Large single-cell files are linked from a local mirror when one exists (BB_LOCAL_MIRROR, a directory holding
# verbatim copies of GEO and GDC downloads) and the local size equals the size reported by the source; otherwise they
# are downloaded. All inputs are open access.
#
#   bash analysis/ltr10f-colonocytes/fetch_data.sh               # fetch what is missing
#   CHECK_ONLY=1 bash analysis/ltr10f-colonocytes/fetch_data.sh  # only check that every URL answers
#
# Sizes: GSE201336 89 fragment files 125 GB; GSE273194 15 files about 17 GB; GSE184462 7 files 3 GB; the TCGA scATAC
# cancer archive is one 143.6 GB tar (only its 12 colon adenocarcinoma libraries are extracted, by 00_extract_tcga.sh),
# and the TCGA cancer-only object 14.9 GB (only its cell table is read).
set -euo pipefail

DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
DL="$DATA/ltr10f-colonocytes/dl"
MIRROR="${BB_LOCAL_MIRROR:-}"   # empty: no mirror, download everything
CHECK_ONLY="${CHECK_ONLY:-0}"

remote_size() {  # remote_size URL  -> Content-Length (GEO, Zenodo, ENCODE); GDC handled separately
  curl -sIL --retry 3 --max-time 120 "$1" | tr -d '\r' | awk -F': ' 'tolower($1)=="content-length"{v=$2} END{print v}'
}

get() {  # get URL DEST [SIZE]
  local url="$1" dest="$2" size="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  local base; base=$(basename "$dest")
  local hit=""
  if [ -n "$MIRROR" ]; then hit=$(find "$MIRROR" -maxdepth 2 -name "$base" -type f 2>/dev/null | head -1 || true); fi
  if [ -n "$hit" ]; then
    [ -n "$size" ] || size=$(remote_size "$url")
    local lsz; lsz=$(stat -c %s "$hit")
    if [ -n "$size" ] && [ "$size" = "$lsz" ]; then ln -sf "$hit" "$dest"; echo "link $hit ($lsz bytes, matches source)"; return 0; fi
    echo "mirror copy of $base has $lsz bytes, source reports '$size'; downloading" >&2
  fi
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -C - -o "$dest.part" "$url"   # resumes a partial download
  mv "$dest.part" "$dest"
}

# GDC publication files are not indexed by the GDC files API; sizes and md5 sums are from the GDC open-access manifest
# of the TCGA-ATAC-Seq-2024 publication page.
TCGA_TAR_SIZE=143610689268    # md5 996814dcc63c6a99ddd2000754866302
TCGA_H5AD_SIZE=14874675448    # md5 4056afa2aa60073a49f15e90cbd64f72

# ------------------------------------------------------------ reference files
get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz" "$PUB/hg38/rmsk.txt.gz"
if [ "$CHECK_ONLY" != "1" ] && [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz" "$PUB/hg38/hg38.fa.gz"
  gunzip -c "$PUB/hg38/hg38.fa.gz" > "$PUB/hg38/hg38.fa"
fi
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "$PUB/raw/gencode_v44_annotation.gtf.gz"
get "https://github.com/Boyle-Lab/Blacklist/raw/master/lists/hg38-blacklist.v2.bed.gz" "$DL/ref/hg38-blacklist.v2.bed.gz"
get "https://bismap.hoffmanlab.org/raw/hg38/k100.umap.bed.gz" "$DL/ref/k100.umap.bed.gz"

# ------------------------------------------------------------ Becker et al. 2022 (GSE201336) and author labels
GEO=https://ftp.ncbi.nlm.nih.gov/geo/samples
while read -r f; do
  g=${f%%_*}
  get "$GEO/${g:0:7}nnn/$g/suppl/$f" "$DL/gse201336/$f"
done < analysis/ltr10f-colonocytes/inputs/gse201336_files.txt
# Cell labels after the authors' filtering (Google Drive folder linked from github.com/winstonbecker/scCRC_continuum)
GD="https://drive.usercontent.google.com/download?export=download&confirm=t&id"
get "$GD=1Jc6K84-rQARHeZnjnCy1VzmlFVTUZQbV" "$DL/becker_labels/epithelial_celltypes_atac.tsv"
get "$GD=1LKNg2bxGcmmSEHO3PderWKK2hqUC-0oe" "$DL/becker_labels/stromal_celltypes_atac.tsv"
get "$GD=17a9JlMDXzfB0_uzQRWd316GuH-ED6lwq" "$DL/becker_labels/immune_celltypes_atac.tsv"
get "https://raw.githubusercontent.com/winstonbecker/scCRC_continuum/main/hubmap_htan_metadata_atac_and_rna_final.csv" \
    "$DL/becker_labels/hubmap_htan_metadata_atac_and_rna_final.csv"

# ------------------------------------------------------------ GSE273194 control ascending colon, author labels (Zenodo)
while read -r f; do
  g=${f%%_*}
  get "$GEO/${g:0:7}nnn/$g/suppl/$f" "$DL/gse273194/$f"
done < analysis/ltr10f-colonocytes/inputs/gse273194_files.txt
get "https://zenodo.org/api/records/21508422/files/scATAC_cell_metadata.csv/content" \
    "$DL/gse273194_labels/scATAC_cell_metadata.csv"

# ------------------------------------------------------------ GSE184462 (Zhang et al. 2021) colon libraries and metadata
while read -r f; do
  g=${f%%_*}
  get "$GEO/${g:0:7}nnn/$g/suppl/$f" "$DL/gse184462/$f"
done < analysis/ltr10f-colonocytes/inputs/gse184462_files.txt
get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE184nnn/GSE184462/suppl/GSE184462_metadata.tsv.gz" \
    "$DL/gse184462_labels/GSE184462_metadata.tsv.gz"

# ------------------------------------------------------------ TCGA scATAC (Sundaram et al. 2024, GDC TCGA-ATAC-Seq-2024)
get "https://api.gdc.cancer.gov/data/a7765b5f-a606-4657-94ed-4c2a85bf3f39" "$DL/tcga/Cancer_scATACseq_data.tar.gz" "$TCGA_TAR_SIZE"
get "https://api.gdc.cancer.gov/data/aa46df89-f600-49e6-876e-25a8815fd249" \
    "$DL/tcga/tcga_canceronly_top50klogtfidf_221011.h5ad" "$TCGA_H5AD_SIZE"

# ------------------------------------------------------------ Roadmap chromHMM 15-state (hg38 liftover) and metadata
RM=https://egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/coreMarks/jointModel/final
get "https://egg2.wustl.edu/roadmap/data/byFileType/metadata/EID_metadata.tab" "$DL/roadmap/EID_metadata.tab"
for e in $(seq -f "E%03g" 1 129); do
  case "$e" in E060|E064) continue ;; esac   # not part of the 127 reference epigenomes
  get "$RM/${e}_15_coreMarks_hg38lift_mnemonics.bed.gz" "$DL/roadmap/${e}_15_coreMarks_hg38lift_mnemonics.bed.gz"
done

# ------------------------------------------------------------ ENCODE H3K27ac fold change over control (GRCh38)
# colonic mucosa ENCSR078LIZ, ENCSR327XTS, ENCSR175XPY; rectal mucosa ENCSR447OHF, ENCSR305ISQ; HCT116 ENCSR661KMA
for f in ENCFF004SRJ ENCFF650EZM ENCFF220ZKF ENCFF705FGY ENCFF907XXC ENCFF417BKP; do
  get "https://www.encodeproject.org/files/$f/@@download/$f.bigWig" "$DL/encode/$f.bigWig"
done

# ------------------------------------------------------------ single-nucleus and single-cell RNA (gene-level matrices)
# Becker et al. 2022 snRNA-seq (GSE201348; same donors as the scATAC) and the authors' RNA cell labels (same Drive folder)
get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE201nnn/GSE201348/suppl/GSE201348_RAW.tar" "$DL/gse201348/GSE201348_RAW.tar"
get "$GD=17uo3Xs2BY8k4_psomuKIc7YDKiYcEnCD" "$DL/becker_labels_rna/epithelial_celltypes_rna.tsv"
get "$GD=1HTeUdOJYAngj1QDOMnx1RwwWZXDojpvg" "$DL/becker_labels_rna/stromal_celltypes_rna.tsv"
get "$GD=1hul6CFhrYGRf0fg3CNJ3BszQEv73aCW-" "$DL/becker_labels_rna/immune_celltypes_rna.tsv"
# Pelka et al. 2021 scRNA-seq of colorectal tumours and matched normal colon (GSE178341)
for f in GSE178341_crc10x_full_c295v4_submit.h5 GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz \
         GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz; do
  get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178341/suppl/$f" "$DL/gse178341/$f"
done
echo "fetch_data.sh done"
