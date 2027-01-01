#!/usr/bin/env bash
# Download the public files used by analysis/islet-cytokine-sstr2.
#
# Destination: DL = ${BB_DATA:-data}/islet-cytokine-sstr2/dl. Run from the repository root. Files that already exist
# and are non-empty (or symbolic links to a local copy of the same public file) are skipped, so a second run downloads
# nothing. All inputs are open access (about 1.5 GB, most of it the HPAP CELLxGENE file and the single-cell matrices).
#
#   bash analysis/islet-cytokine-sstr2/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/islet-cytokine-sstr2/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/islet-cytokine-sstr2/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
UA="Mozilla/5.0 (compatible; generic-research-client/1.0)"
GEO=https://ftp.ncbi.nlm.nih.gov/geo
CXG=https://datasets.cellxgene.cziscience.com

get() {  # get URL DEST [EXPECTED_BYTES]
  local url="$1" dest="$2" bytes="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; exit 1 ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fL -A "$UA" --retry 4 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- bulk RNA-seq of human islets with cytokines
# 20 donors, vehicle or interleukin-1 beta plus interferon gamma for 18 h: batch-corrected normalized counts deposited
# by the authors (log2-like scale).
get "$GEO/series/GSE310nnn/GSE310965/suppl/GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx" \
    "$DL/geo/GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx" 8131714
# 19 donors, untreated or interleukin-1 beta plus interferon gamma for 24 h: raw counts.
get "$GEO/series/GSE251nnn/GSE251911/suppl/GSE251911_CYT_RNA-seq_Raw_Count_Matrix.txt.gz" \
    "$DL/geo/GSE251911_CYT_RNA-seq_Raw_Count_Matrix.txt.gz" 2078027
# Eizirik et al. 2012: 5 islet preparations, control or interleukin-1 beta plus interferon gamma for 48 h: one
# Cufflinks GTF with transcript RPKM per sample, mapped to genes with the UCSC hg19 refGene table.
for s in GSM865291_ID1_ctl GSM865292_ID1_cyt GSM865293_ID2_ctl GSM865294_ID2_cyt GSM865295_ID3_ctl \
         GSM865296_ID3_cyt GSM865297_ID4_ctl GSM865298_ID4_cyt GSM865299_ID5_ctl GSM865300_ID5_cyt; do
  gsm=${s%%_*}
  get "$GEO/samples/GSM865nnn/$gsm/suppl/$s.gtf.gz" "$DL/geo/GSE35296/$s.gtf.gz"
done
get "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/refGene.txt.gz" "$DL/ucsc/hg19_refGene.txt.gz"

# ---------------------------------------------------------------- single-cell RNA-seq of human islets with cytokines
# GSE218316: hashtag-multiplexed islets (untreated, interleukin-1 beta plus interferon gamma, and other stresses),
# with the authors' per-cell condition and cell-type labels.
get "$GEO/series/GSE218nnn/GSE218316/suppl/GSE218316_metadata_percell.csv.gz" "$DL/geo/GSE218316/GSE218316_metadata_percell.csv.gz"
for s in GSM6740278_D1_24h GSM6740279_D2_24h GSM6740280_D2_72h GSM6740282_D3_24h GSM6740283_D3_72h; do
  gsm=${s%%_*}
  for x in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
    get "$GEO/samples/GSM6740nnn/$gsm/suppl/${s}_$x" "$DL/geo/GSE218316/${s}_$x"
  done
done
# GSE251730 (Stancill et al. 2024): three islet preparations, untreated (S1), interleukin-1 beta plus interferon gamma
# for 6 h (S4) or 18 h (S6).
for s in GSM7986587_Rep1_S1 GSM7986590_Rep1_S4 GSM7986591_Rep1_S6 GSM7986594_Rep2_S1 GSM7986597_Rep2_S4 \
         GSM7986599_Rep2_S6 GSM7986602_Rep3_S1 GSM7986605_Rep3_S4 GSM7986607_Rep3_S6; do
  gsm=${s%%_*}
  for x in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
    get "$GEO/samples/GSM7986nnn/$gsm/suppl/${s}_$x" "$DL/geo/GSE251730/${s}_$x"
  done
done

# ---------------------------------------------------------------- islets of donors with type 1 diabetes
# nPOD laser-captured single islets (GSE284772; Affymetrix HTA 2.0, platform GPL17586).
get "$GEO/series/GSE284nnn/GSE284772/matrix/GSE284772_series_matrix.txt.gz" "$DL/geo/GSE284772_series_matrix.txt.gz" 45127846
# Platform table (probe set ID and gene assignment): the table section of the platform record alone, as SOFT text from
# the GEO platform page (186 MB, CRLF line ends); the family SOFT file also holds every sample (7.6 GB). The table
# used here has MD5 f86c5fb627119b477f552e1647c0c4c9 (uncompressed, LF line ends), checked below.
GPL17586="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL17586&targ=self&form=text&view=data"
if [ "$CHECK_ONLY" = "1" ]; then
  get "$GPL17586" /dev/null
elif [ ! -s "$DL/geo/GPL17586_platform_table.tsv.gz" ]; then
  get "$GPL17586" "$DL/geo/GPL17586_platform.soft.txt"
  tr -d '\r' < "$DL/geo/GPL17586_platform.soft.txt" \
    | awk '/^!platform_table_begin/{f=1; next} /^!platform_table_end/{f=0} f' > "$DL/geo/GPL17586_platform_table.tsv.part"
  md5=$(md5sum < "$DL/geo/GPL17586_platform_table.tsv.part" | cut -d' ' -f1)
  if [ "$md5" != f86c5fb627119b477f552e1647c0c4c9 ]; then
    echo "ERROR: GPL17586 platform table has MD5 $md5, not the f86c5fb627119b477f552e1647c0c4c9 used here" >&2; exit 1
  fi
  gzip -n < "$DL/geo/GPL17586_platform_table.tsv.part" > "$DL/geo/GPL17586_platform_table.tsv.gz.part"
  mv "$DL/geo/GPL17586_platform_table.tsv.gz.part" "$DL/geo/GPL17586_platform_table.tsv.gz"
  rm -f "$DL/geo/GPL17586_platform_table.tsv.part" "$DL/geo/GPL17586_platform.soft.txt"
fi
# Human Pancreas Analysis Program islets (Fasolino et al. 2022), CZ CELLxGENE Discover dataset
# 37b21763-7f0f-41ae-9001-60bad6e2841d (donors without diabetes, with autoantibodies, or with type 1 diabetes).
get "$CXG/b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad" "$DL/cxg/hpap_b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad" 818925065

# ---------------------------------------------------------------- sorted human alpha and beta cells (Blodgett et al. 2015)
get "$GEO/series/GSE67nnn/GSE67543/suppl/GSE67543_rna.seq.tpm.xlsx" "$DL/geo/GSE67543_rna.seq.tpm.xlsx" 4148788

echo "fetch_data: done ($DL)"
