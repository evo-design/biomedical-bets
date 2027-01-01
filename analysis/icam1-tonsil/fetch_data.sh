#!/usr/bin/env bash
# Download every public input used by analysis/icam1-tonsil.
#
# Destination: DL = ${BB_DATA:-data}/icam1-tonsil/dl. Run from the repository root.
# Files that already exist and are non-empty are skipped. All inputs are open access; none needs a login.
# Needs curl, tabix (htslib) and python3; set TABIX to choose the tabix binary (default: tabix next to BB_PYTHON, else PATH).
#
#   bash analysis/icam1-tonsil/fetch_data.sh               # download what is missing (about 380 MB)
#   CHECK_ONLY=1 bash analysis/icam1-tonsil/fetch_data.sh  # only check that every URL answers
set -euo pipefail

DATA="${BB_DATA:-data}"
DL="$DATA/icam1-tonsil/dl"
A=analysis/icam1-tonsil
CHECK_ONLY="${CHECK_ONLY:-0}"
PY="${BB_PYTHON:-python3}"
PYBIN="$(dirname "$(command -v "$PY")")"
TABIX="${TABIX:-$( [ -x "$PYBIN/tabix" ] && echo "$PYBIN/tabix" || command -v tabix )}"
FAILED=0

check() {  # check URL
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
  curl -sSfL --retry 3 --retry-delay 10 -o "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

region() {  # region URL REGION DEST: remote tabix query of a bgzipped, indexed file (header kept)
  local url="$1" reg="$2" dest="$3"
  if [ "$CHECK_ONLY" = "1" ]; then check "$url"; check "$url.tbi"; return 0; fi
  if [ -s "$dest" ]; then echo "have $dest"; return 0; fi
  mkdir -p "$(dirname "$dest")"
  echo "tabix $url $reg -> $dest"
  # tabix saves the remote index in the working directory, so run it inside the destination folder.
  local absdest
  absdest="$(cd "$(dirname "$dest")" && pwd)/$(basename "$dest")"
  ( cd "$(dirname "$dest")" && "$TABIX" -h "$url" "$reg" > "$absdest.part" )
  [ -s "$absdest.part" ] || { echo "empty tabix result for $url $reg" >&2; exit 1; }
  mv "$absdest.part" "$absdest"
}

FG=https://storage.googleapis.com/finngen-public-data-r12
# ---------------------------------------------------------------- FinnGen release 12 (Kurki et al. 2023)
# Gene-level loss-of-function burden results for all 2,466 endpoints (one row per gene mask and endpoint), the
# variants in each gene's mask, and the release manifest (case and control counts).
get "$FG/lof/data/finngen_R12_lof.txt.gz" "$DL/finngen/finngen_R12_lof.txt.gz"
get "$FG/lof/data/finngen_R12_lof_variants.txt" "$DL/finngen/finngen_R12_lof_variants.txt"
get "$FG/summary_stats/finngen_R12_manifest.tsv" "$DL/finngen/finngen_R12_manifest.tsv"
# Single-variant summary statistics (GRCh38) for chr19:10.0-10.6 Mb, which holds ICAM1, for the tonsil endpoints.
for EP in J10_CHRONTONSADEN J10_TONSILLECTOMY J10_PERITONSABSC J10_TONSILLITIS J10_UPPERDIS; do
  region "$FG/summary_stats/release/finngen_R12_${EP}.gz" "19:10000000-10600000" "$DL/finngen/${EP}_chr19_10.0-10.6Mb.tsv"
done
# SuSiE fine-mapping of chronic tonsil and adenoid disease. The file names contigs "chr19" and its header line is
# not marked with "#", so the header is read from the first block of the file and the rows are appended.
SUS="$FG/finemap/full/susie/finngen_R12_J10_CHRONTONSADEN.SUSIE.snp.bgz"
SDEST="$DL/finngen/J10_CHRONTONSADEN.SUSIE_chr19_9.5-11.0Mb.tsv"
if [ "$CHECK_ONLY" = "1" ]; then check "$SUS"; check "$SUS.tbi"
elif [ -s "$SDEST" ]; then echo "have $SDEST"
else
  mkdir -p "$(dirname "$SDEST")"
  SABS="$(cd "$(dirname "$SDEST")" && pwd)/$(basename "$SDEST")"
  echo "tabix $SUS chr19:9500000-11000000 -> $SDEST"
  ( set +o pipefail; curl -sfL -r 0-65535 "$SUS" | gzip -dc 2>/dev/null | head -1 > "$SABS.part" )
  grep -q '^trait' "$SABS.part" || { echo "unexpected SuSiE header in $SUS" >&2; exit 1; }
  ( cd "$(dirname "$SDEST")" && "$TABIX" "$SUS" chr19:9500000-11000000 >> "$SABS.part" )
  [ "$(wc -l < "$SABS.part")" -gt 1 ] || { echo "empty tabix result for $SUS" >&2; exit 1; }
  mv "$SABS.part" "$SABS"
fi

# ---------------------------------------------------------------- FinnGen release 10 plasma proteomics pQTLs
# Olink (ICAM1) and SomaScan (seq.4342.10, ICAM-1) per-variant results for chr19:9.8-10.8 Mb. These files have no
# header line; the columns are CHR POS ID REF ALT ALT_FREQ BETA SE T_STAT P N.
PQ=https://storage.googleapis.com/finngen-public-data-r10/omics/proteomics/release_2023_03_02/data
region "$PQ/Olink/pQTL/Olink_Batch1_ICAM1.txt.gz" "19:9800000-10800000" "$DL/pqtl/Olink_ICAM1_chr19_9.8-10.8Mb.tsv"
region "$PQ/Somascan/pQTL/SomaScan_Batch2_seq.4342.10.txt.gz" "19:9800000-10800000" "$DL/pqtl/SomaScan_4342.10_chr19_9.8-10.8Mb.tsv"

# ---------------------------------------------------------------- gnomAD v4.1 (GraphQL API)
# Exome and genome allele counts by population for the frameshift and its intronic partner.
GQ='query($v:String!){variant(variantId:$v, dataset:gnomad_r4){variantId rsids exome{ac an populations{id ac an}} genome{ac an populations{id ac an}}}}'
for V in 19-10283576-C-CG 19-10279738-T-C; do
  dest="$DL/gnomad/gnomad_v4_${V}.json"
  if [ "$CHECK_ONLY" = "1" ]; then check "https://gnomad.broadinstitute.org/api"; continue; fi
  if [ -s "$dest" ]; then echo "have $dest"; continue; fi
  mkdir -p "$(dirname "$dest")"
  echo "gnomAD $V -> $dest"
  "$PY" -c 'import json,sys; print(json.dumps({"query": sys.argv[1], "variables": {"v": sys.argv[2]}}))' "$GQ" "$V" |
    curl -sSf --retry 3 --retry-delay 10 -H 'Content-Type: application/json' --data @- https://gnomad.broadinstitute.org/api > "$dest.part"
  grep -q '"exome"' "$dest.part" || { echo "unexpected gnomAD answer for $V" >&2; cat "$dest.part" >&2; exit 1; }
  mv "$dest.part" "$dest"
  sleep 2
done

# ---------------------------------------------------------------- GENCODE v44 gene annotation (locus map)
get "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    "${BB_PUBLIC:-$DATA/public}/raw/gencode_v44_annotation.gtf.gz"

if [ "$CHECK_ONLY" = "1" ]; then
  [ "$FAILED" = "0" ] || { echo "$FAILED URL(s) failed" >&2; exit 1; }
fi
echo "fetch_data.sh done"
