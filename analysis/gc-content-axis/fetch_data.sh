#!/usr/bin/env bash
# Download the public inputs of the gc-content-axis analysis. Run from the repository root:
#   bash analysis/gc-content-axis/fetch_data.sh
#   CHECK_ONLY=1 bash analysis/gc-content-axis/fetch_data.sh    # only check that every URL answers
# Files land under ${BB_DATA:-data}/gc-content-axis/ (GEO series matrices and count tables, MANE Select annotation;
# about 40 MB) and the shared ${BB_PUBLIC:-data/public}/ (HGNC symbols, UCSC hg38 genome). Existing files are kept,
# so a second run downloads nothing and the GEO records keep the state they had on the first download
# (24-25 December 2026; see ACCESS_DATE). All inputs are open access.
set -euo pipefail
DATA="${BB_DATA:-data}"
PUB="${BB_PUBLIC:-$DATA/public}"
D="$DATA/gc-content-axis"
GEO="$D/geo"
CHECK_ONLY="${CHECK_ONLY:-0}"
mkdir -p "$GEO" "$D/mane" "$PUB/data/hgnc" "$PUB/hg38"
FTP=https://ftp.ncbi.nlm.nih.gov/geo

get() {  # get <url> <destination>
  if [ "$CHECK_ONLY" = "1" ]; then
    code=$(curl -sL --retry 3 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
    case "$code" in 200|206|226) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; exit 1 ;; esac
    return
  fi
  if [ -s "$2" ]; then echo "have $2"; return; fi
  echo "fetch $1"
  curl -fsSL --retry 5 --retry-delay 10 -o "$2.part" "$1"
  mv "$2.part" "$2"
  sleep 1
}
series() {  # series <GSE> <file name in the series folder> <matrix|suppl>
  local gse="$1" stub="${1:0:${#1}-3}nnn"
  get "$FTP/series/$stub/$gse/$3/$2" "$GEO/$2"
}
[ "$CHECK_ONLY" = "1" ] || [ -s "$D/ACCESS_DATE" ] || date -u +"%Y-%m-%d" > "$D/ACCESS_DATE"

# Sorted blood neutrophils, systemic lupus erythematosus (SLE) and controls
#   GSE326777: University of Washington series (SLE, RA, Sjogren and controls); 25 of its libraries are also in GSE261866
series GSE326777 GSE326777_series_matrix.txt.gz matrix
series GSE326777 GSE326777_gene_counts_matrix.tsv.gz suppl
#   GSE261866: earlier deposit from the same laboratory (15 SLE, 12 controls)
series GSE261866 GSE261866_series_matrix.txt.gz matrix
series GSE261866 GSE261866_gene_counts.txt.gz suppl
#   GSE293224: Liverpool and Bangkok series (adult and paediatric SLE, controls)
series GSE293224 GSE293224_series_matrix.txt.gz matrix
series GSE293224 GSE293224_Grace_counts_raw.csv.gz suppl
#   Held-out neutrophil series: GSE149050 (sorted PMN, interferon-negative and -positive SLE), GSE309422, GSE153781
series GSE149050 GSE149050_Bulk_Human_RawCounts.txt.gz suppl
series GSE309422 GSE309422_series_matrix.txt.gz matrix
series GSE309422 GSE309422_SLE-2025-mRNA-counts.csv.gz suppl
series GSE153781 GSE153781_series_matrix.txt.gz matrix
series GSE153781 GSE153781_mRNA_FPKM.txt.gz suppl

# CD14+ or classical monocytes, systemic sclerosis (SSc) and controls
series GSE303431 GSE303431_series_matrix.txt.gz matrix
series GSE303431 GSE303431_raw_counts.csv.gz suppl
series GSE196070 GSE196070_series_matrix.txt.gz matrix
series GSE196070 GSE196070_raw_counts_matrix.txt.gz suppl

# Gene annotation: MANE Select v1.5 exons (GC content of each gene's mature transcript), HGNC symbols and locations
get https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz \
    "$D/mane/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz"
get https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt \
    "$PUB/data/hgnc/hgnc_complete_set.tsv"
# UCSC hg38 genome (shared; about 3 GB uncompressed)
if [ "$CHECK_ONLY" = "1" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
elif [ ! -s "$PUB/hg38/hg38.fa" ]; then
  get https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz "$PUB/hg38/hg38.fa.gz"
  gunzip "$PUB/hg38/hg38.fa.gz"
else
  echo "have $PUB/hg38/hg38.fa"
fi
echo "done"
