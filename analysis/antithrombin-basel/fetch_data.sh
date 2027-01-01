#!/usr/bin/env bash
# Download every public input used by analysis/antithrombin-basel.
#
# Destination: DL = ${BB_DATA:-data}/antithrombin-basel/dl (see shared/paths.py). Run from the repository root.
# Files that already exist and are non-empty are kept, so a second run downloads nothing. All inputs are open-access
# FinnGen release 12 summary statistics (Kurki et al. 2023) or the public FinnGen browser API; none needs a login.
#
#   bash analysis/antithrombin-basel/fetch_data.sh               # download what is missing (under 1 MB of rows)
#   CHECK_ONLY=1 bash analysis/antithrombin-basel/fetch_data.sh  # only check that the file URLs answer
#
# The summary-statistics files are bgzipped and tabix-indexed on the public bucket, so only the rows covering the two
# SERPINC1 variants are read, by remote tabix query. To keep whole files instead, download the listed URLs and their
# .tbi files. Needs curl, tabix (htslib; BB_TABIX to override, default: tabix next to BB_PYTHON, else PATH) and
# Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/antithrombin-basel/dl"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
CHECK_ONLY="${CHECK_ONLY:-0}"
FAILED=0

check() {  # check URL: ask for the first byte
  local code
  code=$(curl -sL --retry 3 --retry-delay 5 -r 0-0 -o /dev/null -w '%{http_code}' --max-time 120 "$1" || true)
  case "$code" in 200|206) echo "ok   $code  $1" ;; *) echo "FAIL $code  $1" >&2; FAILED=$((FAILED + 1)) ;; esac
}

get() {  # get URL DEST
  local url="$1" dest="$2"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL DEST REGION...   remote tabix query; the file's first line (column names) goes on top
  local url="$1" dest="$2"; shift 2
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $* -> $dest"
  local tmp; tmp=$(mktemp -d)
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode().rstrip('\r'))" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5 6 7 8; do   # public servers sometimes refuse connections; retry with back-off
    if ( cd "$tmp" && "$TABIX" "$url" "$@" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $*" >&2; exit 1; }
  grep -v '^#' "$tmp/rows.tsv" | tr -d '\r' >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

# SERPINC1 (GRCh38): antithrombin Basel p.Pro73Leu rs121909551 at 1:173,914,743 G>A and antithrombin Dublin
# p.Val30Glu rs2227624 at 1:173,914,872 A>T (comparator). One window covers both.
WIN=1:173914743-173914872
FG=https://storage.googleapis.com/finngen-public-data-r12

# ------------------------------------------------ FinnGen R12 endpoint manifest (case and control counts)
get "$FG/summary_stats/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"

# ------------------------------------------------ FinnGen R12 release GWAS (about 500,000 Finns)
for EP in I9_VTE I9_PULMEMB I9_PHLETHROMBDVTLOW I9_STR C_STROKE I9_TIA I9_MI_STRICT I9_CHD I9_IHD D3_COAGOTHER; do
  region "$FG/summary_stats/release/finngen_R12_${EP}.gz" "$DL/finngen/release_${EP}.tsv" "$WIN"
done

# ------------------------------------------------ FinnGen R12 x UK Biobank meta-analysis files (UKBB_* columns)
for EP in I9_VTE I9_PULMEMB I9_PHLETHROMBDVTLOW I9_STR C_STROKE I9_TIA I9_MI_STRICT I9_CHD; do
  region "$FG/meta_analysis/ukbb/summary_stats/finngen_R12_${EP}_meta_out.tsv.gz" "$DL/finngen/ukbb_meta_${EP}.tsv" "$WIN"
done

# ------------------------------------------------ FinnGen R12 x MVP x UK Biobank meta-analysis files (MVP_EUR_* columns)
# Only endpoints present in this meta-analysis are used (myocardial infarction, ischaemic heart disease, pulmonary
# embolism).
for EP in I9_MI_STRICT I9_IHD I9_PULMEMB; do
  region "$FG/meta_analysis/mvp_ukbb/summary_stats/${EP}_meta_out.tsv.gz" "$DL/finngen/mvp_ukbb_meta_${EP}.tsv" "$WIN"
done

# ------------------------------------------------ FinnGen R12 Kanta laboratory values: antithrombin activity
# (OMOP concept 3000515), rank-normalized values.
region "$FG/lab_values/summary_stats/finngen_R12_3000515.gz" "$DL/finngen/lab_3000515.tsv" "$WIN"
# Kanta laboratory GWAS summary table (number of people with a measurement for each OMOP concept)
get "$FG/lab_values/analysis_documentation/Kanta_labs_GWAS_results_v2_summary.txt" "$DL/finngen/kanta_labs_summary.txt"

# ------------------------------------------------ FinnGen R12 browser API: variant record of rs121909551
# (genotyping chip flags, imputation INFO, heterozygote count, gnomAD frequencies)
get "https://r12.finngen.fi/api/variant/1:173914743-G-A" "$DL/api/finngen_r12_variant_1_173914743_G_A.json"

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
