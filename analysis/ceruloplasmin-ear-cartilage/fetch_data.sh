#!/usr/bin/env bash
# Download every public input used by analysis/ceruloplasmin-ear-cartilage.
#
# Destination follows shared/paths.py:  DL = ${BB_DATA:-data}/ceruloplasmin-ear-cartilage/dl
# Run from the repository root. Files that already exist and are non-empty are skipped, so a second run downloads
# nothing. All inputs are public and need no login (about 1.9 GB).
#
#   bash analysis/ceruloplasmin-ear-cartilage/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/ceruloplasmin-ear-cartilage/fetch_data.sh  # only check that the URLs answer
#
# Inputs
#   1. GSE301379 (Lin et al. 2025, Science): 10x filtered matrices of rabbit and mouse ear-pinna wounds, days 0, 5,
#      and 10 (rabbit days 0 and 10 in duplicate), one tar.gz per GEO sample (GSM9081854 to GSM9081861).
#   2. GSE182141 (Rivadeneira et al. 2025, bioRxiv): raw 10x matrices of Acomys and Mus ear-punch wounds, days 0, 3,
#      5, 10, and 15 (GSE182141_RAW.tar).
#   3. GSE224433 (Tomasso et al. 2023, Science Advances): day-15 healing ear-punch single-cell count table and cell
#      metadata with the depositors' cell-type labels.
#   4. McCabe et al. 2025, Journal of Proteome Research, Table S2 (ear-punch proteomics, sample totals), from figshare.
#   5. Gawriluk et al. 2016, Nature Communications, Supplementary Data 1 (ear-hole bulk RNA, Acomys and Mus), from
#      the PMC open-access bucket.
#   6. GSE113081 (Brant et al. 2019, PLoS One): back-skin wound RNA-seq counts, Acomys and Mus.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/ceruloplasmin-ear-cartilage/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
GEO=https://ftp.ncbi.nlm.nih.gov/geo
mkdir -p "$DL"

check() {
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  echo "downloading $url"
  curl -sSL --retry 5 --retry-delay 10 --max-time 3600 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

for f in GSM9081854_Mouse_5dpi_scRNA-seq.tar.gz GSM9081855_Mouse_10dpi_ear_pinna_scRNA-seq.tar.gz \
         GSM9081856_Mouse_0dpi_ear_pinna_scRNA-seq.tar.gz GSM9081857_Rabbit_5dpi_scRNA-seq.tar.gz \
         GSM9081858_Rabbit_10dpi_replicate_2_scRNA-seq.tar.gz GSM9081859_Rabbit_10dpi_replicate_1_scRNA-seq.tar.gz \
         GSM9081860_Rabbit_0dpi_replicate_2_scRNA-seq.tar.gz GSM9081861_Rabbit_0dpi_replicate_1_scRNA-seq.tar.gz; do
  gsm="${f%%_*}"
  get "$GEO/samples/GSM9081nnn/$gsm/suppl/$f" "$DL/$f"
done
get "$GEO/series/GSE182nnn/GSE182141/suppl/GSE182141_RAW.tar" "$DL/GSE182141_RAW.tar"
get "$GEO/series/GSE224nnn/GSE224433/suppl/GSE224433_count_table.txt.gz" "$DL/GSE224433_count_table.txt.gz"
get "$GEO/series/GSE224nnn/GSE224433/suppl/GSE224433_cell-metadata.txt.gz" "$DL/GSE224433_cell-metadata.txt.gz"
get "https://ndownloader.figshare.com/files/55496515" "$DL/mccabe_tableS2.xlsx"
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC4848467.1/ncomms11164-s2.xlsx" "$DL/ncomms11164-s2.xlsx"
get "$GEO/series/GSE113nnn/GSE113081/suppl/GSE113081_aco_vs_mus_genes_counts_matrix.txt.gz" \
    "$DL/GSE113081_aco_vs_mus_genes_counts_matrix.txt.gz"

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = "0" ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
fi
