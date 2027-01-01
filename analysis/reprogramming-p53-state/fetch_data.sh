#!/usr/bin/env bash
# Download every public input used by analysis/reprogramming-p53-state.
#
# Destination: DL = ${BB_DATA:-data}/reprogramming-p53-state/dl. Run from the repository root. Files that already exist
# and are non-empty are skipped. All inputs are open access (about 32 MB).
#
#   bash analysis/reprogramming-p53-state/fetch_data.sh                # download what is missing
#   CHECK_ONLY=1 bash analysis/reprogramming-p53-state/fetch_data.sh   # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/reprogramming-p53-state/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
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

GEO=https://ftp.ncbi.nlm.nih.gov/geo/series
# GSE165177 (Gill et al. 2022, eLife): RNA-seq of dermal fibroblasts from three donors through maturation phase
# transient reprogramming (log2 reads per million, two files) and the series matrix with sample annotations.
for f in GSE165177_Log2_RPM_Transient_reprogramming.txt.gz GSE165177_Log2_RPM_Transient_reprogramming_part2_170621.txt.gz; do
  get "$GEO/GSE165nnn/GSE165177/suppl/$f" "$DL/geo/$f"
done
get "$GEO/GSE165nnn/GSE165177/matrix/GSE165177_series_matrix.txt.gz" "$DL/geo/GSE165177_series_matrix.txt.gz"

# GSE130727 (Casella et al. 2019, Nucleic Acids Research): gene counts for eight in vitro senescence models
# (WI-38, IMR-90, HUVEC, and HAEC; replicative exhaustion, irradiation, doxorubicin, and oncogenic RAS).
get "$GEO/GSE130nnn/GSE130727/suppl/GSE130727_RAW.tar" "$DL/geo/GSE130727_RAW.tar"
for p in GPL16791 GPL20301; do
  get "$GEO/GSE130nnn/GSE130727/matrix/GSE130727-${p}_series_matrix.txt.gz" "$DL/geo/GSE130727-${p}_series_matrix.txt.gz"
done

# GSE113957 (Fleischer et al. 2018, Genome Biology): FPKM of dermal fibroblasts from donors aged 1 to 96 years.
get "$GEO/GSE113nnn/GSE113957/suppl/GSE113957_fpkm.txt.gz" "$DL/geo/GSE113957_fpkm.txt.gz"
for p in GPL16791 GPL18573; do
  get "$GEO/GSE113nnn/GSE113957/matrix/GSE113957-${p}_series_matrix.txt.gz" "$DL/geo/GSE113957-${p}_series_matrix.txt.gz"
done

# MSigDB hallmark gene sets v2024.1 (E2F targets and G2/M checkpoint, used to remove proliferation genes).
get "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/h.all.v2024.1.Hs.symbols.gmt" \
    "$DL/msigdb/h.all.v2024.1.Hs.symbols.gmt"

if [ "$CHECK_ONLY" = "1" ]; then
  echo "$FAILED URL(s) failed"; [ "$FAILED" = "0" ]
fi
