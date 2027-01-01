#!/usr/bin/env bash
# Download every public input used by analysis/mediator-knockdown-isgs (about 6.7 GB in total).
#
# Destination: DL = ${BB_DATA:-data}/mediator-knockdown-isgs/dl (see shared/paths.py).
# Run from the repository root. Files that already exist and are non-empty are skipped, so local copies of the same
# public files can be placed (or linked) there first to avoid downloading them again. All inputs are open access.
#
#   bash analysis/mediator-knockdown-isgs/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/mediator-knockdown-isgs/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/mediator-knockdown-isgs/dl"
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
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 15 -A "Mozilla/5.0" -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

size_is() {  # size_is FILE BYTES: stop if a pinned file does not have the recorded size
  if [ "$CHECK_ONLY" = "1" ]; then return 0; fi
  local n
  n=$(stat -L -c %s "$1")
  if [ "$n" != "$2" ]; then echo "size mismatch: $1 has $n bytes, expected $2" >&2; exit 1; fi
}

# ---------------------------------------------------------------- X-Atlas/Orion differential-expression tables (PIE release)
# arcinstitute/PIE_x_atlas_orion, pinned commit; HCT116 3,395,023,058 bytes, HEK293T 1,820,568,723 bytes (CC BY-NC-SA 4.0)
PIE=https://huggingface.co/datasets/arcinstitute/PIE_x_atlas_orion/resolve/abfa3da0f3bb98c9df9c90082386ed0c7c9282d3
get "$PIE/de/hct116.parquet" "$DL/orion/hct116.parquet"
get "$PIE/de/hek293t.parquet" "$DL/orion/hek293t.parquet"
size_is "$DL/orion/hct116.parquet" 3395023058
size_is "$DL/orion/hek293t.parquet" 1820568723

# ---------------------------------------------------------------- essential-gene screens in K562, RPE1, HepG2 and Jurkat (PIE release)
# arcinstitute/PIE_replogle_nadig_essential, pinned commit; 295,093,449 / 330,585,250 / 270,954,797 / 322,822,645 bytes
PIN=https://huggingface.co/datasets/arcinstitute/PIE_replogle_nadig_essential/resolve/5119439699a8a02b0f6ebe593cf0dd373891bd37
for f in K562 RPE1 hepg2 jurkat; do
  get "$PIN/de/$f.parquet" "$DL/essential/$f.parquet"
done
size_is "$DL/essential/K562.parquet" 295093449
size_is "$DL/essential/RPE1.parquet" 330585250
size_is "$DL/essential/hepg2.parquet" 270954797
size_is "$DL/essential/jurkat.parquet" 322822645

# ---------------------------------------------------------------- Replogle et al. 2022 K562 genome-wide Perturb-seq pseudobulk
# figshare article 20029387, K562_gwps_normalized_bulk_01.h5ad (z-normalized mean expression per perturbation), 374,587,922 bytes
get "https://ndownloader.figshare.com/files/35773217" "$DL/gwps/K562_gwps_normalized_bulk_01.h5ad"
size_is "$DL/gwps/K562_gwps_normalized_bulk_01.h5ad" 374587922

# ---------------------------------------------------------------- HGNC complete set (current and previous gene symbols)
# Not versioned by URL; the analysis used the release last modified 2026-12-18 (sha256 of the uncompressed table
# fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165). Only previous-symbol mapping is used, so a newer
# release should give the same results; a different checksum is reported as a note.
if [ "$CHECK_ONLY" = "1" ] || [ ! -s "$DL/hgnc/hgnc_complete_set.txt.gz" ]; then
  get "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt" "$DL/hgnc/hgnc_complete_set.txt"
  if [ "$CHECK_ONLY" != "1" ]; then gzip -n "$DL/hgnc/hgnc_complete_set.txt"; fi
fi
if [ "$CHECK_ONLY" != "1" ]; then
  h=$(gzip -dc "$DL/hgnc/hgnc_complete_set.txt.gz" | sha256sum | cut -d' ' -f1)
  if [ "$h" != "fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165" ]; then
    echo "note: HGNC table differs from the 2026-12-18 release used for the page (sha256 $h)" >&2
  fi
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) did not answer" >&2; exit 1; fi
echo "fetch_data: all inputs present"
