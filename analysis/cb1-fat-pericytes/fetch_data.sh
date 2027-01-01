#!/usr/bin/env bash
# Download every public input used by analysis/cb1-fat-pericytes.
#
# Destination: DL = ${BB_DATA:-data}/cb1-fat-pericytes. Run from the repository root. Files that already exist and are
# non-empty are kept, so a second run downloads nothing. All inputs are open access (about 5 GB).
#
#   bash analysis/cb1-fat-pericytes/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/cb1-fat-pericytes/fetch_data.sh   # only check that every URL answers
#
# GEO_CACHE may name a directory holding GEO files under their GEO names (for example a copy made for another
# analysis); a file found there with the expected size is linked instead of downloaded.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/cb1-fat-pericytes"
CHECK_ONLY="${CHECK_ONLY:-0}"
GEO_CACHE="${GEO_CACHE:-}"
FAILED=0
UA="Mozilla/5.0 (compatible; generic-research-client/1.0)"
mkdir -p "$DL"

get() {  # get URL DEST [EXPECTED_BYTES]
  local url="$1" dest="$2" bytes="${3:-}"
  if [ "$CHECK_ONLY" = "1" ]; then
    local code
    code=$(curl -sL -A "$UA" --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$url" || true)
    case "$code" in 200|206) echo "ok   $code  $url" ;; *) echo "FAIL $code  $url" >&2; FAILED=$((FAILED + 1)) ;; esac
    return 0
  fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  local name; name=$(basename "$dest")
  if [ -n "$GEO_CACHE" ] && [ -s "$GEO_CACHE/$name" ]; then
    if [ -z "$bytes" ] || [ "$(stat -L -c %s "$GEO_CACHE/$name")" = "$bytes" ]; then
      ln -s "$(readlink -f "$GEO_CACHE/$name")" "$dest"; echo "link $GEO_CACHE/$name -> $dest"; return 0
    fi
  fi
  echo "get  $url -> $dest"
  curl -fsSL -A "$UA" --retry 5 --retry-delay 10 -o "$dest.part" "$url"
  if [ -n "$bytes" ] && [ "$(stat -c %s "$dest.part")" != "$bytes" ]; then
    echo "size mismatch for $url" >&2; exit 1
  fi
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ Emont et al. 2022, GEO GSE176171: human and mouse white-fat 10x snRNA-seq
# Count matrices of both species and the authors' cell metadata (donor, depot, cell type and subtype labels).
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176171/suppl
get "$G/GSE176171_cell_metadata.tsv.gz"         "$DL/gse176171/GSE176171_cell_metadata.tsv.gz"         28423178
get "$G/GSE176171_Hs10X.counts.barcodes.tsv.gz" "$DL/gse176171/GSE176171_Hs10X.counts.barcodes.tsv.gz" 659346
get "$G/GSE176171_Hs10X.counts.features.tsv.gz" "$DL/gse176171/GSE176171_Hs10X.counts.features.tsv.gz" 233057
get "$G/GSE176171_Hs10X.counts.mtx.gz"          "$DL/gse176171/GSE176171_Hs10X.counts.mtx.gz"          774265254
get "$G/GSE176171_Mm10X.counts.barcodes.tsv.gz" "$DL/gse176171/GSE176171_Mm10X.counts.barcodes.tsv.gz" 1187198
get "$G/GSE176171_Mm10X.counts.features.tsv.gz" "$DL/gse176171/GSE176171_Mm10X.counts.features.tsv.gz" 194498
get "$G/GSE176171_Mm10X.counts.mtx.gz"          "$DL/gse176171/GSE176171_Mm10X.counts.mtx.gz"          963582758

# ------------------------------------------------ Miranda et al. 2025, GEO GSE295708: 18 pooled human subcutaneous fat snRNA-seq
# libraries (lean, obese, and after weight loss), unfiltered Cell Ranger matrices (all barcodes, so empty droplets are kept).
get "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE295nnn/GSE295708/matrix/GSE295708_series_matrix.txt.gz" \
    "$DL/gse295708/GSE295708_series_matrix.txt.gz"
for i in $(seq 0 17); do
  gsm=GSM$((8955403 + i)); p=$((i + 1))
  for s in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
    get "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8955nnn/$gsm/suppl/${gsm}_Pool_${p}_$s" "$DL/gse295708/${gsm}_Pool_${p}_$s"
  done
done

# ------------------------------------------------ Sarvari et al. 2021, GEO GSE160729: mouse epididymal fat snRNA-seq (6 samples)
# Unfiltered matrices with the authors' list of nuclei that passed their quality control (qc.txt).
i=0
for s in LFD_E1 LFD_E2 LFD_E3 HFD_E1 HFD_E2 HFD_E3; do
  gsm=GSM$((4878207 + i)); i=$((i + 1))
  for x in barcodes.txt.gz genes.txt.gz mtx.gz qc.txt.gz; do
    get "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4878nnn/$gsm/suppl/${gsm}_${s}.$x" "$DL/gse160729/${gsm}_${s}.$x"
  done
done

# ------------------------------------------------ MGI mouse-human orthology (HOM_MouseHumanSequence.rpt; we used the copy of
# December 27, 2026: 15,099,058 bytes, md5 9b6a05f6476d465cae604e35ef98cfe9). The report is updated regularly, so a
# later copy may change the ortholog count slightly.
get "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt" "$DL/mgi/HOM_MouseHumanSequence.rpt"

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"; [ "$FAILED" = "0" ]
fi
