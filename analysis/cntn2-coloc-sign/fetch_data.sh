#!/usr/bin/env bash
# Download every public input used by analysis/cntn2-coloc-sign (run from the repository root).
#
# Destination: DL = ${BB_DATA:-data}/cntn2-coloc-sign/dl (see shared/paths.py). Files that already exist and are
# non-empty are kept, so a second run downloads nothing. An Open Targets dataset directory may be a symbolic link to an
# existing complete copy of the same release; links are only checked, never written to. The analysis used copies
# downloaded on December 25-27, 2026. All inputs are open access.
#
#   bash analysis/cntn2-coloc-sign/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/cntn2-coloc-sign/fetch_data.sh  # only check that every source answers
#
# Inputs
#   Open Targets Platform release 26.12 parquet outputs (study, credible_set, credible_set_variant, colocalisation,
#     target), http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/<dataset>/ (the HTTPS address of the
#     same server was unreachable from our cluster in December 2026; HTTP serves identical files)
#   FinnGen release 12 summary statistics (GRCh38), hard cardiovascular disease (I9_CVD_HARD), chr1:204,400,000-
#     205,700,000 (the CNTN2 region) by remote tabix, and the release manifest
#   Pan-UK Biobank flat file (GRCh37), phecode 411 (ischemic heart disease), 1:204,350,000-205,700,000 by remote tabix
#   Ensembl REST (GRCh38): CNTN2 gene coordinates (reference copy only; no script reads it)
#   UCSC liftOver chain hg38ToHg19 (to place GRCh38 variants on GRCh37)
# Needs curl, gzip, and the tabix command (htslib; BB_TABIX to override).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/cntn2-coloc-sign/dl"
TABIX="${BB_TABIX:-tabix}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0
OTURL="http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output"
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
PU=https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files
CHAIN="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz"
ENS=https://rest.ensembl.org
mkdir -p "$DL"/{finngen,panukb,ensembl,ucsc}

check() {  # check URL: a 1-byte range request must answer 200 or 206
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST (whole file)
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  if [ -L "$(dirname "$dest")" ]; then
    echo "ERROR: $dest is missing from a linked copy; remove the link to download afresh" >&2; exit 1
  fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 8 --retry-delay 15 --retry-all-errors -C - -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL REGION DEST MODE: rows in REGION by remote tabix, header line on top, gzipped.
  # MODE = hash: the header is the '#' line printed by tabix -H (FinnGen); MODE = first: the header is the first line
  # of the bgzip stream (Pan-UKBB flat files).
  local url="$1" reg="$2" dest="$3" mode="$4" tmp t
  if [ "$CHECK_ONLY" = "1" ]; then check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  echo "tabix $url $reg -> $dest"
  tmp=$(mktemp -d)
  for t in 1 2 3 4 5 6; do
    if (cd "$tmp" && rm -f hdr.tsv rows.tsv && case "$mode" in
          hash)  "$TABIX" -H "$url" | tail -1 > hdr.tsv && [ -s hdr.tsv ] ;;
          first) curl -fsS --max-time 120 -r 0-262143 -o head.gz "$url" \
                   && { (gzip -dc head.gz 2>/dev/null || true) | head -1 > hdr.tsv; } && [ -s hdr.tsv ] ;;
        esac && "$TABIX" "$url" "$reg" > rows.tsv); then
      break
    fi
    echo "retry $t for $url" >&2; sleep $((15 * t))
    [ "$t" = 6 ] && { echo "FAILED $url" >&2; rm -rf "$tmp"; exit 1; }
  done
  [ -s "$tmp/rows.tsv" ] || { echo "no rows in $reg for $url" >&2; rm -rf "$tmp"; exit 1; }
  cat "$tmp/hdr.tsv" "$tmp/rows.tsv" | gzip -n > "$dest.part"; mv "$dest.part" "$dest"; rm -rf "$tmp"
}

# ------------------------------------------------ Open Targets Platform 26.12 (bulk parquet)
# Release 26.12 is fixed: study has 2 parquet files, credible_set 1, credible_set_variant 20, colocalisation 200,
# target 1. A
# dataset that already has all its files is not listed again; otherwise the server directory is listed and every
# missing file is downloaded.
for spec in study:2 credible_set:1 credible_set_variant:20 colocalisation:200 target:1; do
  ds="${spec%%:*}"; n="${spec##*:}"
  if [ "$CHECK_ONLY" = "1" ]; then check "$OTURL/$ds/"; continue; fi
  mkdir -p "$DL/opentargets_26.12/$ds"   # on a clean checkout the directory does not exist yet
  have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  if [ "$have" -lt "$n" ]; then
    listing=$(curl -fsSL --retry 5 --retry-delay 20 --max-time 300 "$OTURL/$ds/")
    files=$(printf '%s\n' "$listing" | grep -o 'href="[^"/?]*\.parquet"' | sed 's/^href="//; s/"$//' | sort -u)
    [ -n "$files" ] || { echo "ERROR: no parquet files listed at $OTURL/$ds/" >&2; exit 1; }
    for f in $files; do
      dest="$DL/opentargets_26.12/$ds/$f"
      [ -s "$dest" ] && continue
      get "$OTURL/$ds/$f" "$dest"
    done
    have=$(find -L "$DL/opentargets_26.12/$ds" -maxdepth 1 -name '*.parquet' -size +0 | wc -l)
  fi
  echo "have $DL/opentargets_26.12/$ds ($have of $n parquet files)"
  [ "$have" -ge "$n" ] || { echo "ERROR: $ds incomplete" >&2; exit 1; }
done

# ------------------------------------------------ FinnGen release 12 (GRCh38)
get "$FG/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
region "$FG/release/finngen_R12_I9_CVD_HARD.gz" "1:204400000-205700000" "$DL/finngen/I9_CVD_HARD_cntn2.tsv.gz" hash

# ------------------------------------------------ Pan-UK Biobank (release 2020, GRCh37)
region "$PU/phecode-411-both_sexes.tsv.bgz" "1:204350000-205700000" "$DL/panukb/phecode-411-both_sexes_cntn2.tsv.gz" first

# ------------------------------------------------ Ensembl REST: gene coordinates
for g in CNTN2; do
  get "$ENS/lookup/symbol/homo_sapiens/$g?content-type=application/json" "$DL/ensembl/gene_$g.json"
done

# ------------------------------------------------ UCSC liftOver chain
get "$CHAIN" "$DL/ucsc/hg38ToHg19.over.chain.gz"

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = 0 ] || { echo "$FAILED source(s) did not answer" >&2; exit 1; }
  echo "all sources answer"
fi
echo "fetch_data.sh done"
