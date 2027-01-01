#!/usr/bin/env bash
# Download every public input used by analysis/c2orf76-myeloma-clones.
#
# Destination: DL = ${BB_DATA:-data}/c2orf76-myeloma-clones. Run from the repository root. Files that already exist and
# are non-empty are skipped. All inputs are open access (no login or data access agreement). About 5.2 GB in total,
# 4.2 GB of it the GSE232988 h5ad.
#
#   bash analysis/c2orf76-myeloma-clones/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/c2orf76-myeloma-clones/fetch_data.sh  # only check that every URL answers
#
# LOCAL_CACHE: a colon-separated list of directories searched for a file of the same name (and size, where given)
# before downloading; a match is copied instead. Our runs pointed it at earlier downloads of the same GEO and PRIDE
# files on the lab's storage.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/c2orf76-myeloma-clones"
PUB="${BB_PUBLIC:-$DATA/public}"
CHECK_ONLY="${CHECK_ONLY:-0}"
LOCAL_CACHE="${LOCAL_CACHE:-}"
FAILED=0

get() {  # get URL DEST [EXPECTED_BYTES [CACHE_NAME]]
  local url="$1" dest="$2" bytes="${3:-}" cname="${4:-$(basename "$2")}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206|350) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  local d
  IFS=':' read -r -a dirs <<< "$LOCAL_CACHE"
  for d in "${dirs[@]}"; do
    [ -n "$d" ] || continue
    if [ -s "$d/$cname" ] && { [ -z "$bytes" ] || [ "$(stat -L -c %s "$d/$cname")" = "$bytes" ]; }; then
      cp -L "$d/$cname" "$dest.part" && mv "$dest.part" "$dest"
      return 0
    fi
  done
  echo "get  $url -> $dest"
  curl -fL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

GEO=https://ftp.ncbi.nlm.nih.gov/geo

# ---------------------------------------------------------------- GSE193531 (Boiarsky et al. 2022), 10x 3' scRNA of CD138+ marrow cells
get $GEO/series/GSE193nnn/GSE193531/suppl/GSE193531_umi-count-matrix.csv.gz "$DL/geo/GSE193531_umi-count-matrix.csv.gz" 54673549
get $GEO/series/GSE193nnn/GSE193531/suppl/GSE193531_cell-level-metadata.csv.gz "$DL/geo/GSE193531_cell-level-metadata.csv.gz" 529303

# ---------------------------------------------------------------- GSE232988 (Bergiers et al. 2025), authors' integrated h5ad with BCR clonotype flags
get $GEO/series/GSE232nnn/GSE232988/suppl/GSE232988_Integrated_processed_data.h5ad.gz \
    "$DL/geo/GSE232988_Integrated_processed_data.h5ad.gz" 4195301090

# ---------------------------------------------------------------- GSE293872, 10x 5' scRNA of sorted marrow B-lineage cells (gene expression files only;
# the series' "vdj" files repeat the expression matrices, so no BCR contigs are public)
for s in GSM8892285:AL1 GSM8892287:AL2 GSM8892289:AL3 GSM8892291:AL4 GSM8892293:AL5 GSM8892295:HA1 GSM8892297:HA2 \
         GSM8892299:HA3 GSM8892301:MM1 GSM8892303:MM10 GSM8892305:MM11 GSM8892307:MM2 GSM8892309:MM3 GSM8892311:MM4 \
         GSM8892313:MM5 GSM8892315:MM6 GSM8892317:MM7 GSM8892319:MM8 GSM8892321:MM9; do
  gsm=${s%%:*}; name=${s##*:}
  for part in barcodes.tsv features.tsv matrix.mtx; do
    f="${gsm}_${name}_gex_${part}.gz"
    get "$GEO/samples/${gsm:0:7}nnn/$gsm/suppl/$f" "$DL/geo/GSE293872/$f"
  done
done

# ---------------------------------------------------------------- GSE175384 (Alameda et al. 2021), bulk MARS-seq of sorted normal and clonal plasma cells
get $GEO/series/GSE175nnn/GSE175384/suppl/GSE175384_Counts.txt.gz "$DL/geo/GSE175384_Counts.txt.gz" 3015814
get $GEO/series/GSE175nnn/GSE175384/matrix/GSE175384_series_matrix.txt.gz "$DL/geo/GSE175384_series_matrix.txt.gz" 5643

# ---------------------------------------------------------------- PRIDE PXD078279, DIA proteomes of CD138+ marrow cells (MGUS, smouldering and new myeloma)
PRIDE=https://ftp.pride.ebi.ac.uk/pride/data/archive/2026/12/PXD078279
get $PRIDE/report.pg_matrix_94samplesrecon_noCont_Paradeisi.tsv "$DL/pride/PXD078279_pg_matrix.tsv" 5494679 PXD078279_pg_matrix.tsv
get $PRIDE/experiment_annotation_94samples_Paradeisi.tsv "$DL/pride/PXD078279_annotation.tsv" 10821 PXD078279_annotation.tsv

# ---------------------------------------------------------------- GENCODE v44 gene coordinates (chromosome positions for the copy-number check)
get https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz \
    "$PUB/raw/gencode_v44_annotation.gtf.gz" 49721965

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = "0" ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
  echo "all URLs answer"
fi
