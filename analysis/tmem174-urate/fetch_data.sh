#!/usr/bin/env bash
# Download every public input used by analysis/tmem174-urate.
#
# Destinations follow shared/paths.py: DL = ${BB_DATA:-data}/tmem174-urate/dl
# Run from the repository root. Files that already exist and are non-empty are kept (a symbolic link to an existing
# copy of the same public file counts). All inputs are open-access summary statistics or public web APIs (region queries only, a few MB in all).
#
#   bash analysis/tmem174-urate/fetch_data.sh               # download what is missing (about 2 MB)
#   CHECK_ONLY=1 bash analysis/tmem174-urate/fetch_data.sh  # only check that the sources answer
#
# Requires curl, tabix (htslib with remote-file support) and Python 3 (for the API pulls in 00_fetch_api.py).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/tmem174-urate/dl"
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
A=analysis/tmem174-urate
FAILED=0

check() {  # check URL: 1-byte range request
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
  curl -fsSL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL REGION DEST: the file's first (header) line, then a remote tabix query of a bgzipped, indexed file
  local url="$1" reg="$2" dest="$3"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  # the first 64 kB go to a file first, so that head closing the pipe early can never interrupt curl
  curl -fsL -r 0-65535 -o "$dest.head" "$url"
  { gzip -dc < "$dest.head" 2>/dev/null || true; } | head -1 > "$dest.part"
  rm -f "$dest.head"
  local tmp; tmp=$(mktemp -d)
  # tabix caches the remote index in the working directory, so run it in a scratch directory.
  ( cd "$tmp" && tabix "$url" "$reg" ) >> "$dest.part"
  rm -rf "$tmp"
  if [ "$(wc -l < "$dest.part")" -lt 3 ]; then echo "ERROR: empty tabix result for $url $reg" >&2; exit 1; fi
  mv "$dest.part" "$dest"
}

# ---------------------------------------------------------------- FinnGen release R12 (public, GRCh38)
FG=https://storage.googleapis.com/finngen-public-data-r12
# Endpoint manifest (case and control counts) and the Kanta laboratory-value summary (sample sizes).
get "$FG/summary_stats/finngen_R12_manifest.tsv" "$DL/finngen_r12/finngen_R12_manifest.tsv"
get "$FG/lab_values/analysis_documentation/Kanta_labs_GWAS_results_v2_summary.txt" "$DL/finngen_r12/Kanta_labs_GWAS_results_v2_summary.txt"
# Two regions: the TMEM171-TMEM174 locus on chr5 (rs17632159 at 73,135,655; T123I at 73,173,611; Y139N at 73,173,658)
# and ABCG2 Q141K (rs2231142, chr4:88,131,171), the allele-orientation and positive control.
LOC="5:73100000-73250000"
ABCG2="4:88130500-88132000"
for E in GOUT_STRICT M13_GOUT; do
  region "$FG/summary_stats/release/finngen_R12_${E}.gz" "$LOC" "$DL/finngen_r12/locus_${E}.tsv"
  region "$FG/summary_stats/release/finngen_R12_${E}.gz" "$ABCG2" "$DL/finngen_r12/abcg2_${E}.tsv"
done
# Kanta laboratory values: serum urate (OMOP 3026493) and serum phosphate (OMOP 3003458), inverse-rank-normalised.
for L in 3026493 3003458; do
  region "$FG/lab_values/summary_stats/finngen_R12_${L}.gz" "$LOC" "$DL/finngen_r12/locus_kanta_${L}.tsv"
  region "$FG/lab_values/summary_stats/finngen_R12_${L}.gz" "$ABCG2" "$DL/finngen_r12/abcg2_kanta_${L}.tsv"
done

# ---------------------------------------------------------------- UK Biobank exomes, Backman et al. 2021 (GWAS Catalog)
# Harmonised single-variant summary statistics for serum urate (GCST90079045) and serum phosphate (GCST90079037).
# Plain HTTP: the HTTPS endpoint of ftp.ebi.ac.uk refused connections from our cluster on 25 December 2026.
GC=http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90079001-GCST90080000
# (These deposited files hold rare variants only, so ABCG2 Q141K is not in them.)
for G in GCST90079045 GCST90079037; do
  region "$GC/$G/harmonised/$G.h.tsv.gz" "$LOC" "$DL/backman2021/locus_${G}.tsv"
done

# ---------------------------------------------------------------- web APIs: Genebass, Ensembl, GWAS Catalog, gnomAD
if [ "$CHECK_ONLY" = "1" ]; then
  check "https://main.genebass.org/api/phenotypes"
  check "https://rest.ensembl.org/info/ping?content-type=application/json"
  check "https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id=rs199655211"
else
  $PY -I $A/00_fetch_api.py "$DL"
fi

if [ "$CHECK_ONLY" = "1" ] && [ "$FAILED" -gt 0 ]; then echo "$FAILED source(s) failed" >&2; exit 1; fi
echo "fetch_data.sh done"
