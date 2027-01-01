#!/usr/bin/env bash
# Download every public input used by analysis/c3orf85-hdl.
#
# Destination (shared/paths.py): DL = ${BB_DATA:-data}/c3orf85-hdl/dl
# Run from the repository root. Files that already exist and are non-empty are kept.
#
#   bash analysis/c3orf85-hdl/fetch_data.sh               # download what is missing (about 17 GB, mostly colocalisation)
#   CHECK_ONLY=1 bash analysis/c3orf85-hdl/fetch_data.sh  # only check that the sources answer
#
# Inputs
#   Open Targets Platform release 26.12, parquet outputs (Buniello et al. 2025), from the EBI FTP server over HTTP:
#     http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/<file>.parquet
#     datasets: target, study, credible_set, credible_set_variant, l2g_prediction, colocalisation
#     (the HTTPS address of the same server was unreachable from our cluster in December 2026; HTTP serves identical files)
#   Human Protein Atlas release 26.0, single-cell type expression (nCPM):
#     https://v26.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip (versioned host; Last-Modified 10 November 2026,
#     16,426,358 bytes; SHA-256 checked below)
#
# A dataset directory may be a symbolic link to an existing complete mirror of the same release; such links are only
# checked, never written to.
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/c3orf85-hdl/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
FAILED=0

check() {  # check URL: 1-byte range request
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ -s "$dest" ]; then return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked mirror; remove the link to download the dataset afresh" >&2
    exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 5 --retry-delay 20 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- Open Targets Platform 26.12
for ds in target study credible_set credible_set_variant l2g_prediction colocalisation; do
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
  files=$(printf '%s\n' "$listing" | grep -o 'href="[^"/?]*\.parquet"' | sed 's/^href="//; s/"$//' | sort -u)
  n=$(printf '%s\n' "$files" | grep -c . || true)
  if [ "$n" -eq 0 ]; then echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; fi
  for f in $files; do get "$OTURL/$ds/$f" "$DL/opentargets_26.12/$ds/$f"; done
  have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ---------------------------------------------------------------- Human Protein Atlas 26.0
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://v26.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip"
else
  get "https://v26.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip" "$DL/hpa_v26/rna_single_cell_type.tsv.zip"
  echo "2fdc5094f0182400e6a611ddf66b1251a4c703e45ae0ef72196fae62452160de  $DL/hpa_v26/rna_single_cell_type.tsv.zip" \
    | sha256sum -c - || { echo "ERROR: HPA 26 single-cell file does not match its SHA-256" >&2; exit 1; }
fi

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = "0" ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
fi
echo "fetch_data.sh done"
