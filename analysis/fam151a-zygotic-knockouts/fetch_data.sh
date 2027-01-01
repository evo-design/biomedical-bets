#!/usr/bin/env bash
# Download every public input used by analysis/fam151a-zygotic-knockouts.
#
# Destinations follow shared/paths.py: DL = ${BB_DATA:-data}/fam151a-zygotic-knockouts/dl
# Run from the repository root. Files that already exist and are non-empty are kept (a symbolic link to an existing
# copy of the same public file counts). All inputs are public (no login or data access agreement).
#
#   bash analysis/fam151a-zygotic-knockouts/fetch_data.sh               # download what is missing (about 300 MB)
#   CHECK_ONLY=1 bash analysis/fam151a-zygotic-knockouts/fetch_data.sh  # only check that the sources answer
#
# Requires curl and Python 3 (for the API pulls in 00_fetch_api.py).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/fam151a-zygotic-knockouts/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
A=analysis/fam151a-zygotic-knockouts
FAILED=0

check() {  # check URL: 1-byte range request
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- Yan et al. 2013 (GEO GSE36552): single-cell RNA-seq
# of human oocytes, zygotes, cleavage embryos, and blastocysts; per-cell RPKM tables (one GEO sample file per cell).
GEO=https://ftp.ncbi.nlm.nih.gov/geo
get "$GEO/series/GSE36nnn/GSE36552/matrix/GSE36552_series_matrix.txt.gz" "$DL/gse36552/GSE36552_series_matrix.txt.gz"
if [ "$CHECK_ONLY" = "1" ]; then
  check "$GEO/samples/GSM896nnn/GSM896803/suppl/GSM896803_Sample_M21.expression.txt.gz"
else
  # the per-cell expression files named in the series matrix (!Sample_supplementary_file lines)
  zcat "$DL/gse36552/GSE36552_series_matrix.txt.gz" | grep '^!Sample_supplementary_file' | tr '\t' '\n' | tr -d '"' \
    | grep 'expression.txt.gz$' | sed 's#^ftp://#https://#' | sort -u > "$DL/gse36552/expression_urls.txt"
  n=$(wc -l < "$DL/gse36552/expression_urls.txt")
  if [ "$n" -lt 100 ]; then echo "ERROR: only $n expression files listed in the GSE36552 series matrix" >&2; exit 1; fi
  while read -r url; do get "$url" "$DL/gse36552/cells/$(basename "$url")"; done < "$DL/gse36552/expression_urls.txt"
  echo "GSE36552: $n per-cell expression files"
fi

# ---------------------------------------------------------------- Petropoulos et al. 2016 (ArrayExpress E-MTAB-3929):
# single-cell RNA-seq of human preimplantation embryos, embryonic days 3 to 7 (RPKM table and sample annotation).
AE=https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/929/E-MTAB-3929/Files
get "$AE/rpkm.txt" "$DL/emtab3929/rpkm.txt"
get "$AE/E-MTAB-3929.sdrf.txt" "$DL/emtab3929/E-MTAB-3929.sdrf.txt"

# ---------------------------------------------------------------- HGNC complete set (monthly archive, December 2026)
get "https://storage.googleapis.com/public-download-files/hgnc/archive/archive/monthly/tsv/hgnc_complete_set_2026-12-01.txt" \
    "$DL/hgnc/hgnc_complete_set_2026-12-01.txt"

# ---------------------------------------------------------------- web APIs: gnomAD v4.1, InterPro, UniProt
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://gnomad.broadinstitute.org/"
  check "https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/Q8WW52/"
else
  $PY -I $A/00_fetch_api.py "$DL"
fi

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
echo "fetch_data.sh done"
