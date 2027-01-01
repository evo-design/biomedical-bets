#!/usr/bin/env bash
# Download every public input used by analysis/dlk1-clock-age.
#
# Destination: DL = ${BB_DATA:-data}/dlk1-clock-age/dl (see shared/paths.py). Run from the repository root.
# Files that already exist and are non-empty are kept, so a second run downloads nothing. All inputs are open-access
# public files or public APIs; none needs a login. The Open Targets colocalisation table is the large one (about 12 GB).
#
#   bash analysis/dlk1-clock-age/fetch_data.sh               # download what is missing
#   CHECK_ONLY=1 bash analysis/dlk1-clock-age/fetch_data.sh  # only check that the URLs answer
#
# FinnGen and Pan-UK Biobank summary statistics are bgzipped and tabix-indexed on their servers, so only the DLK1
# region is read, by remote tabix query. Needs curl, tabix (BB_TABIX; default: tabix next to BB_PYTHON, else PATH)
# and Python (BB_PYTHON, default python3).
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/dlk1-clock-age/dl"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${BB_TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
CHECK_ONLY="${CHECK_ONLY:-0}"
A=analysis/dlk1-clock-age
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

region() {  # region URL DEST REGION   remote tabix query; the file's first line (column names) goes on top
  local url="$1" dest="$2" reg="$3"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  local tmp; tmp=$(mktemp -d)
  curl -fsSL --retry 10 --retry-delay 20 --retry-connrefused --retry-all-errors -r 0-65535 -o "$tmp/head.gz" "$url"
  "$PY" -I -c "import sys,zlib; d=zlib.decompressobj(31).decompress(open(sys.argv[1],'rb').read()); print(d.split(b'\n')[0].decode().rstrip('\r'))" \
    "$tmp/head.gz" > "$dest.part"
  local ok=0
  for attempt in 1 2 3 4 5 6; do
    if ( cd "$tmp" && "$TABIX" "$url" "$reg" > rows.tsv ); then ok=1; break; fi
    echo "  tabix attempt $attempt failed; retrying" >&2; sleep $((attempt * 15))
  done
  [ "$ok" = 1 ] || { echo "remote tabix failed for $url" >&2; exit 1; }
  [ -s "$tmp/rows.tsv" ] || { echo "remote tabix returned no rows for $url $reg" >&2; exit 1; }
  grep -v '^#' "$tmp/rows.tsv" | tr -d '\r' >> "$dest.part"
  rm -rf "$tmp"
  mv "$dest.part" "$dest"
}

# ------------------------------------------------ Lehallier et al. 2019, Nature Medicine, Supplementary Tables
# ST1 (aptamer nomenclature), ST4 (linear model on age), ST7 (weights of the 373-protein plasma proteomic clock).
get "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-019-0673-2/MediaObjects/41591_2019_673_MOESM3_ESM.xlsx" \
    "$DL/lehallier2019/41591_2019_673_MOESM3_ESM.xlsx"

# ------------------------------------------------ Open Targets Platform release 26.12 (parquet; part names as on the
# FTP server): studies, credible sets and their variants, targets, colocalisations.
OT=https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
get "$OT/credible_set/00000000.parquet" "$DL/opentargets_26.12/credible_set/00000000.parquet"
get "$OT/target/00000000.parquet" "$DL/opentargets_26.12/target/00000000.parquet"
for p in 00000000 00000001; do
  get "$OT/study/$p.parquet" "$DL/opentargets_26.12/study/$p.parquet"
done
for i in $(seq 0 19); do
  p=$(printf '%08x' "$i")
  get "$OT/credible_set_variant/$p.parquet" "$DL/opentargets_26.12/credible_set_variant/$p.parquet"
done
for i in $(seq 0 199); do
  p=$(printf 'part-%05d-5f99ff51-f48b-4741-ac17-6008c98154b2-c000.zstd.parquet' "$i")
  get "$OT/colocalisation/$p" "$DL/opentargets_26.12/colocalisation/$p"
done

# ------------------------------------------------ Timmers et al. 2019, eLife: parental lifespan GWAS (GRCh37),
# Edinburgh DataShare handle 10283/3209 (lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz, about 480 MB).
get "https://datashare.ed.ac.uk/server/api/core/bitstreams/d3d9edc2-ade5-453c-82ab-0f7721b3dcc6/content" \
    "$DL/timmers2019/lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz"

# ------------------------------------------------ UCSC liftOver chain, GRCh38 -> GRCh37
get "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz" "$DL/ucsc/hg38ToHg19.over.chain.gz"

# ------------------------------------------------ FinnGen release R12 (Kurki et al. 2023), GRCh38
# chr14:99.7-101.8 Mb (DLK1 transcription start +/- 1 Mb) for three osteoarthritis endpoints; the manifest gives case
# and control counts.
FG=https://storage.googleapis.com/finngen-public-data-r12/summary_stats
get "$FG/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
for E in M13_ARTHROSIS_INCLAVO M13_ARTHROSIS_KNEE M13_ARTHTROSIS_COX; do
  region "$FG/release/finngen_R12_$E.gz" "$DL/finngen/finngen_R12_${E}_dlk1.tsv" 14:99700000-101800000
done

# ------------------------------------------------ Pan-UK Biobank (European ancestry columns used), GRCh37
# chr14:100.1-102.3 Mb in GRCh37 covers the same window; osteoarthrosis (phecode 740) and knee arthrosis (ICD-10 M17).
PAN=https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files
for P in phecode-740-both_sexes icd10-M17-both_sexes; do
  region "$PAN/$P.tsv.bgz" "$DL/panukbb/${P}_dlk1.tsv" 14:100100000-102300000
done

# ------------------------------------------------ Ensembl REST (1000 Genomes EUR LD between DLK1 variants)
if [ "$CHECK_ONLY" != "1" ]; then
  "$PY" "$A/00_fetch_api.py"
fi

if [ "$FAILED" -gt 0 ]; then echo "$FAILED URL(s) failed" >&2; exit 1; fi
echo "fetch_data.sh: done"
