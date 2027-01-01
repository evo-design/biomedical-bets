#!/usr/bin/env bash
# Download every public input used by analysis/age-protein-directions.
#
# Destination: DL = ${BB_DATA:-data}/age-protein-directions/dl (see shared/paths.py). Run from the repository root.
# Files that already exist and are non-empty are kept, so a second run downloads nothing. All inputs are open-access
# public files; none needs a login. The Open Targets colocalisation table is the large one (200 parts, about 12 GB).
#
#   bash analysis/age-protein-directions/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/age-protein-directions/fetch_data.sh  # only check that the URLs answer
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/age-protein-directions/dl"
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
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "get  $url -> $dest"
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ Lehallier et al. 2019, Nature Medicine, Supplementary Tables
# ST1 (SomaScan aptamer nomenclature, UniProt and gene symbols) and ST4 (linear model of each aptamer on age, sex and
# cohort in 4,263 people: Coefficient.Age, q.Age).
get "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-019-0673-2/MediaObjects/41591_2019_673_MOESM3_ESM.xlsx" \
    "$DL/lehallier2019/41591_2019_673_MOESM3_ESM.xlsx"

# ------------------------------------------------ Cao et al. 2025, Genome Medicine, Additional file 1
# ST4 (Mendelian randomization of plasma proteins on five aging phenotypes) and ST9 (observational association of each
# protein with chronological age in the UK Biobank).
get "https://pmc-oa-opendata.s3.amazonaws.com/PMC12535002.1/13073_2025_1558_MOESM1_ESM.xlsx" \
    "$DL/cao2025/13073_2025_1558_MOESM1_ESM.xlsx"

# ------------------------------------------------ Open Targets Platform release 26.12 (parquet; part names as listed
# on the FTP server): studies, credible sets, targets and colocalizations.
OT=https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
get "$OT/credible_set/00000000.parquet" "$DL/opentargets_26.12/credible_set/00000000.parquet"
get "$OT/target/00000000.parquet" "$DL/opentargets_26.12/target/00000000.parquet"
for p in 00000000 00000001; do
  get "$OT/study/$p.parquet" "$DL/opentargets_26.12/study/$p.parquet"
done
for i in $(seq 0 199); do
  p=$(printf 'part-%05d-5f99ff51-f48b-4741-ac17-6008c98154b2-c000.zstd.parquet' "$i")
  get "$OT/colocalisation/$p" "$DL/opentargets_26.12/colocalisation/$p"
done

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
